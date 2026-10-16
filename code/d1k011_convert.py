"""d1k-011: Weiss et al. 2022 raw SEEG (Zenodo 6529724 + 6532325, CC-BY-4.0) -> iEEG-BIDS (BrainVision float32).
Paper: Weiss SA, Sheybani L, Seenarine N, et al. Delta oscillation coupled propagating fast ripples precede epileptiform
discharges in patients with focal epilepsy. Neurobiol Dis 2022;175:105928. doi:10.1016/j.nbd.2022.105928 (PMC12323987).
Run INSIDE a Voyager Job:  python d1k011_convert.py convert [nproc] ; python d1k011_convert.py finalize
Probe facts (probe.json / probe2.json, 2026-10-16): 47 signal .mat (MAT v5 except IO015J blocks = v7.3/HDF5), each one
10-min block at 2 kHz (1,200,000-1,200,001 samples); values float64, NOT on the Nihon Kohden int16 grid -> float32 output.
6529724 files carry an 'EDF Annotations' last row (TAL bytes cast to numbers) -> dropped. IO015J/IO022J are in volts
(|x| <= 0.0032), all others in microvolts (|x| <= 3200) -> scaled to microvolts."""
import csv, glob, json, os, re, shutil, sys
from collections import Counter
from multiprocessing import Pool
import numpy as np

R = os.environ.get("R", "/voyager/ceph/groups/sdp190/bpinto/ieeg-nemar-20261005")
sys.path.insert(0, os.path.join(R, "harness"))
from o5c_B_common import wtsv, wjson, wjson_any, dataset_description, bidsignore, ieeg_sidecar  # noqa

W = os.path.join(R, "work/d1k-011"); SRC = os.path.join(W, "sourcedata_zenodo")
OUT = os.path.join(W, "bids"); REP = os.path.join(W, "reports"); RREC = os.path.join(REP, "rec")
RECS = ("6529724", "6532325"); DOIS = {r: f"10.5281/zenodo.{r}" for r in RECS}
PAPER_DOI = "10.1016/j.nbd.2022.105928"; TASK = "sleep"; SFREQ = 2000.0
UCLA = {"474", "481"}
SCALP = {"FP1", "FP2", "F3", "F4", "C3", "C4", "P3", "P4", "O1", "O2", "F7", "F8", "T3", "T4", "T5", "T6", "FZ", "CZ", "PZ", "A1", "A2", "M1", "M2"}


def parse(fn):
    b = os.path.basename(fn)[:-4]
    for pat, f in ((r"^(4\d\d)(\d)$", None), (r"^(TJU\d{4})(\d)$", None), (r"^(TJU\d{4})_(\d+)$", None),
                   (r"^(IO\d{3}J)_sleep_(\d+)$", None), (r"^(IO\d{3}J)_s(\d+)$", None), (r"^(IO\d{3}J)_s1mp(\d+)$", None),
                   (r"^(IO\d{3}J)_s\d_block(\d+)$", None), (r"^(IO\d{3}J)s_allmp(\d+)$", None)):
        m = re.match(pat, b)
        if m:
            return m.group(1), int(m.group(2))
    raise ValueError(b)


def cell_str(x):
    x = np.asarray(x).ravel()
    return str(x[0]) if x.size else ""


def load(fn):
    """-> data (n_ch, n_samp) float64 as released, raw channel labels"""
    import scipy.io as sio
    b = os.path.basename(fn)
    try:
        m = sio.loadmat(fn)
        k = "eeg_data" if "eeg_data" in m else "eegdata"
        x = m[k]
        if "chanlist" in m:
            names = [cell_str(c) for c in m["chanlist"].ravel()]
        else:
            cn = sio.loadmat(os.path.join(os.path.dirname(fn), b.split("_block")[0] + "_chnames.mat"))
            names = [cell_str(c) for c in cn["chan_name"].ravel()]
    except NotImplementedError:
        import h5py
        with h5py.File(fn, "r") as h:
            x = h["eeg_data"][()].T
            names = ["".join(chr(int(c)) for c in np.asarray(h[r][()]).ravel()) for r in h["chanlist"][()].ravel()]
        cn = sio.loadmat(os.path.join(os.path.dirname(fn), b.split("_block")[0] + "_chnames.mat"))
        alt = [str(s) for s in np.atleast_1d(cn["chname"])]
        assert [a.strip() for a in alt] == [n.strip() for n in names], "IO015J chanlist != chnames"
    if x.shape[0] > x.shape[1]:
        x = x.T
    assert x.shape[0] == len(names), (b, x.shape, len(names))
    return x, [n.strip() for n in names]


def classify(raw_names, flat):
    clean = []
    for n in raw_names:
        c = re.sub(r"-Ref$", "", re.sub(r"^(POL|EEG)\b\s*", "", n.strip())).strip()
        clean.append(c)
    pref = Counter(re.match(r"^([A-Za-z]+)", c).group(1) for c in clean if re.match(r"^[A-Za-z]+\d+$", c))
    rows, seen, k_un = [], Counter(), 0
    for i, (raw, c) in enumerate(zip(raw_names, clean)):
        if raw.strip() == "EDF Annotations":
            rows.append(None); continue
        typ, desc, group = "SEEG", "n/a", "n/a"
        u = c.upper()
        mp = re.match(r"^([A-Za-z]+)(\d+)$", c)
        if c == "":
            k_un += 1; c = f"unlabeled{k_un}"; typ, desc = "MISC", "empty label in the release (unassigned amplifier input)"
        elif re.match(r"^\d+$", c):
            typ, desc = "MISC", "numeric-only label in the release (unassigned amplifier input)"; c = f"input{c}"
        elif re.match(r"^(EKG|ECG)", u):
            typ = "ECG"
        elif u.startswith("EMG"):
            typ = "EMG"
        elif u.startswith("EOG") or u in ("ROC", "LOC"):
            typ = "EOG"
        elif u.startswith("TTL"):
            typ, desc = "TRIG", "TTL input as released"
        elif re.match(r"^DC\d+$", u) or u in ("SPO2", "ETCO2", "PULSE") or re.match(r"^BP\d+$", u):
            typ, desc = "MISC", "auxiliary Nihon Kohden input (DC/SpO2/EtCO2/pulse/BP) as released"
        elif u in ("E", "EZ"):
            typ, desc = "MISC", f"Nihon Kohden '{c}' input as released (not an iEEG contact)"
        elif u in SCALP and (not mp or pref.get(mp.group(1), 0) <= 2):
            typ = "EEG"
        elif re.match(r"^[CD]\d+$", c):
            typ, desc = "MISC", "Nihon Kohden default input label (C/D + input number); not documented as an electrode contact"
        elif mp:
            group = mp.group(1)
        seen[c] += 1
        if seen[c] > 1:
            c = f"{c}dup{seen[c]}"; desc = (desc if desc != "n/a" else "") + " duplicate label in the release"
        status, sdesc = ("bad", "flat: all samples identical") if i in flat else ("good", "n/a")
        rows.append(dict(name=c, type=typ, group=group, status=status, status_description=sdesc, description=desc.strip(), raw=raw))
    return rows


def convert(fn):
    import mne, pybv
    sub, run = parse(fn)
    stem = f"sub-{sub}_task-{TASK}_run-{run:02d}"
    d = os.path.join(OUT, f"sub-{sub}", "ieeg"); os.makedirs(d, exist_ok=True)
    x, names = load(fn)
    scale = 1e6 if np.nanmax(np.abs(x)) < 1.0 else 1.0  # -> microvolts
    xu = x * scale
    flat = set(np.where(xu.std(1) == 0)[0].tolist())
    rows = classify(names, flat)
    keep = [i for i, r in enumerate(rows) if r is not None]
    rows = [rows[i] for i in keep]; xu = xu[keep]
    pybv.write_brainvision(data=xu * 1e-6, sfreq=SFREQ, ch_names=[r["name"] for r in rows], fname_base=stem + "_ieeg",
                           folder_out=d, overwrite=True, unit="µV", fmt="binary_float32")
    rb = mne.io.read_raw_brainvision(os.path.join(d, stem + "_ieeg.vhdr"), preload=True, verbose="error").get_data() * 1e6
    err = float(np.max(np.abs(rb - xu)) / max(float(np.max(np.abs(xu))), 1e-12))
    exact_f32 = bool(np.array_equal(rb.astype(np.float32), xu.astype(np.float32)))
    sd = rb.std(1); mu = rb.mean(1)
    del rb
    site = "UCLA" if sub in UCLA else "TJU"
    ref = ("scalp electrode at Fz (International 10-20 system), UCLA (Weiss et al. 2022, Methods)" if site == "UCLA"
           else "electrode contact positioned in white matter, TJU (Weiss et al. 2022, Methods)")
    with open(os.path.join(d, stem + "_channels.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["name", "type", "units", "low_cutoff", "high_cutoff", "sampling_frequency", "group", "status", "status_description", "description"])
        for r in rows:
            w.writerow([r["name"], r["type"], "µV", 0.1, 600, SFREQ, r["group"], r["status"], r["status_description"], r["description"]])
    n = xu.shape[1]; dur = n / SFREQ
    types = [r["type"] for r in rows]
    wjson(os.path.join(d, stem + "_ieeg.json"), ieeg_sidecar(
        TASK, SFREQ, dur, types, 60, ref, manufacturer="Nihon Kohden", ManufacturersModelName="JE-120 (256-channel long-term monitoring system)",
        HardwareFilters={"Recording bandwidth": {"LowCutoff": 0.1, "HighCutoff": 600, "Source": "Weiss et al. 2022, Methods"}},
        TaskDescription="Interictal iEEG during NREM sleep: one 10-min block selected from the first or second night after implantation (Weiss et al. 2022, Methods). No task.",
        InstitutionName="University of California, Los Angeles" if site == "UCLA" else "Thomas Jefferson University",
        RecordingType="epoched", EpochLength=round(dur, 6), ElectricalStimulation=False))
    rec = dict(sub=sub, run=run, stem=stem, src=os.path.relpath(fn, SRC), site=site, n_channels=len(rows), n_samples=n, duration_s=dur,
               sfreq=SFREQ, scale_to_uV=scale, dropped=[names[i] for i in range(len(names)) if i not in keep],
               types=dict(Counter(types)), flat=[rows[keep.index(i)]["name"] for i in sorted(flat) if i in keep],
               roundtrip=dict(ok=err < 1e-6, max_rel_err=err, equal_to_float32=exact_f32),
               chan=[dict(name=r["name"], type=r["type"], mean=float(mu[j]), std=float(sd[j])) for j, r in enumerate(rows)],
               groups=sorted({(r["name"], r["group"]) for r in rows if r["type"] == "SEEG"}))
    os.makedirs(RREC, exist_ok=True)
    wjson_any(os.path.join(RREC, stem + ".json"), rec)
    print("REC", stem, rec["types"], "rt", rec["roundtrip"], flush=True)
    return rec


def mode_convert(nproc):
    if os.path.exists(os.path.join(OUT, ".nemar")):
        sys.exit("REFUSE: uploaded tree")
    fs = sorted(f for f in glob.glob(os.path.join(SRC, "*", "*.mat")) if "chnames" not in f)
    assert len(fs) == 47, len(fs)
    with Pool(nproc) as p:
        rr = p.map(convert, sorted(fs, key=lambda f: -os.path.getsize(f)), chunksize=1)
    ok = all(r["roundtrip"]["ok"] for r in rr)
    print("CONVERT_OK" if ok else "CONVERT_RT_FAIL", len(rr))
    return 0 if ok else 1


def ridge(recs):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    q = os.path.join(W, "qc"); os.makedirs(q, exist_ok=True)
    rows = [dict(sub=f"sub-{r['sub']}", file=r["stem"], ch=c["name"], type=c["type"], mean=c["mean"], std=c["std"], dur_s=r["duration_s"]) for r in recs for c in r["chan"]]
    with open(os.path.join(q, "chanstats.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    subs = sorted({x["sub"] for x in rows}); xs = np.linspace(-1, 4, 400)
    fig, ax = plt.subplots(figsize=(9, 1 + 0.8 * len(subs)))
    for i, s in enumerate(subs):
        v = np.log10([x["std"] for x in rows if x["sub"] == s and x["type"] == "SEEG" and x["std"] > 0])
        if len(v) > 1:
            bw = 1.06 * v.std() * len(v) ** -0.2 + 1e-3
            k = np.exp(-0.5 * ((xs[:, None] - v[None]) / bw) ** 2).sum(1)
            ax.fill_between(xs, i, i + 0.9 * k / k.max(), alpha=0.6, lw=0.5, edgecolor="k")
    tot = sum(r["duration_s"] for r in recs)
    ax.set_yticks(np.arange(len(subs)) + 0.3); ax.set_yticklabels(subs); ax.set_xlabel("log10 per-channel std (uV), SEEG contacts")
    ax.set_title(f"d1k-011 Weiss 2022 SEEG: {len(recs)} recordings, {tot / 3600:.6f} h"); plt.tight_layout(); plt.savefig(os.path.join(q, "ridge.png"), dpi=150)
    seeg = [x["std"] for x in rows if x["type"] == "SEEG"]
    js = dict(n_recordings=len(recs), n_subjects=len(subs), total_s=round(tot, 6), hours_exact=round(tot / 3600, 6),
              per_sub_h={s: round(sum(r["duration_s"] for r in recs if f"sub-{r['sub']}" == s) / 3600, 6) for s in subs},
              median_std_uV=float(np.median(seeg)), files_median_seeg_std_gt_2000uV=sorted({r["stem"] for r in recs if np.median([c["std"] for c in r["chan"] if c["type"] == "SEEG"]) > 2000}),
              files_median_seeg_std_lt_1uV=sorted({r["stem"] for r in recs if np.median([c["std"] for c in r["chan"] if c["type"] == "SEEG"]) < 1}),
              csv=os.path.join(q, "chanstats.csv"), png=os.path.join(q, "ridge.png"))
    json.dump(js, open(os.path.join(q, "exact.json"), "w"), indent=1)
    print("QC", json.dumps(js))
    return js


def mode_finalize():
    recs = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(RREC, "*.json")))]
    assert len(recs) == 47, len(recs)
    meta = {r: json.load(open(os.path.join(SRC, r, "record.json"))) for r in RECS}
    for r in RECS:
        assert meta[r]["metadata"]["license"]["id"].lower() == "cc-by-4.0", meta[r]["metadata"]["license"]
    authors = [c["name"] for c in meta["6529724"]["metadata"]["creators"]]
    sd = os.path.join(OUT, "sourcedata", "zenodo"); os.makedirs(sd, exist_ok=True)
    for r in RECS:
        shutil.copyfile(os.path.join(SRC, r, "record.json"), os.path.join(sd, f"zenodo_{r}_record.json"))
    shutil.copyfile(os.path.join(SRC, "verify_par.tsv"), os.path.join(sd, "download_md5_verify.tsv"))
    by = {}
    for r in recs:
        by.setdefault(r["sub"], []).append(r)
    for sub, rs in by.items():
        wtsv(os.path.join(OUT, f"sub-{sub}", f"sub-{sub}_scans.tsv"), ["filename", "acq_time", "source_file"],
             sorted([f"ieeg/{r['stem']}_ieeg.vhdr", "n/a", r["src"]] for r in rs))
        names = []
        for r in rs:
            for n, g in r["groups"]:
                if (n, g) not in names:
                    names.append((n, g))
        D = os.path.join(OUT, f"sub-{sub}", "ieeg")
        wtsv(os.path.join(D, f"sub-{sub}_space-Other_electrodes.tsv"), ["name", "x", "y", "z", "size", "group"], [[n, "n/a", "n/a", "n/a", "n/a", g] for n, g in names])
        wjson(os.path.join(D, f"sub-{sub}_space-Other_coordsystem.json"), {"iEEGCoordinateSystem": "Other", "iEEGCoordinateUnits": "n/a",
              "iEEGCoordinateSystemDescription": "No contact coordinates are part of this release (contact MNI coordinates are in the authors' separate MongoDB JSON record, doi:10.5281/zenodo.6451900, not included). group = depth-electrode label (letters of the contact name)."})
    wjson(os.path.join(OUT, "scans.json"), {"acq_time": {"Description": "not released (n/a)"}, "source_file": {"Description": "Zenodo record / file name of the source .mat"}})
    wtsv(os.path.join(OUT, "participants.tsv"), ["participant_id", "site", "n_blocks"], [[f"sub-{s}", "UCLA" if s in UCLA else "TJU", len(v)] for s, v in sorted(by.items())])
    wjson(os.path.join(OUT, "participants.json"), {
        "participant_id": {"Description": "patient code as used in the release file names"},
        "site": {"Description": "recording centre, inferred from the code scheme (3-digit UCLA patient numbers; IO###J / TJU#### Thomas Jefferson University codes). The paper pools 19 UCLA and 27 TJU patients.", "Levels": {"UCLA": "University of California, Los Angeles", "TJU": "Thomas Jefferson University"}},
        "n_blocks": {"Description": "number of 10-min recording blocks of this patient in the release"}})
    tot = sum(r["duration_s"] for r in recs)
    ethics = ["Institutional review boards of Thomas Jefferson University and University of California, Los Angeles; informed consent at each clinical centre (Weiss et al. 2022, Methods)."]
    wjson(os.path.join(OUT, "dataset_description.json"), dataset_description(
        "Weiss-FR-propagation-SEEG: interictal NREM-sleep stereo-EEG (2 kHz) from UCLA and Thomas Jefferson University epilepsy patients",
        authors, "CC-BY-4.0", DOIS["6529724"], "https://zenodo.org/records/6529724",
        [f"https://doi.org/{DOIS['6529724']}", f"https://doi.org/{DOIS['6532325']}", f"https://doi.org/{PAPER_DOI}", "https://github.com/shenweiss/publishedcode"],
        f"Cite the Zenodo records doi:{DOIS['6529724']} and doi:{DOIS['6532325']} ({', '.join(authors)}) and Weiss et al., Neurobiology of Disease 2022;175:105928 (doi:{PAPER_DOI}).",
        ethics, [{"Name": "d1k011_convert.py", "Description": "MAT (v5 / v7.3) -> BrainVision IEEE float32 in microvolts; 'EDF Annotations' rows dropped. Code in code/."}],
        keywords=["stereo-EEG", "epilepsy", "fast ripples", "high-frequency oscillations", "NREM sleep", "interictal"],
        source_version=f"Zenodo 6529724 + 6532325 (published {meta['6529724']['metadata'].get('publication_date')})",
        extra={"SourceDatasets": [{"DOI": f"doi:{DOIS[r]}", "URL": f"https://zenodo.org/records/{r}"} for r in RECS]}))
    cnt = Counter(r["sub"] for r in recs)
    open(os.path.join(OUT, "README"), "w").write(f"""# Interictal NREM-sleep stereo-EEG used in Weiss et al. 2022 (fast-ripple propagation)

Released on Zenodo by {', '.join(authors)} as "{meta['6529724']['metadata']['title']}" (doi:{DOIS['6529724']} and Part II doi:{DOIS['6532325']}, CC BY 4.0):
"Raw iEEG files recorded from SEEG contacts recorded at 2 kHz used in the paper and processed by the scripts provided at
https://github.com/shenweiss/publishedcode". Paper: Weiss SA, Sheybani L, Seenarine N, Fried I, Wu C, Sharan A, Engel J Jr,
Sperling MR, Nir Y, Staba RJ. Delta oscillation coupled propagating fast ripples precede epileptiform discharges in patients
with focal epilepsy. Neurobiology of Disease 2022;175:105928 (doi:{PAPER_DOI}).

## Content
{len(recs)} recordings ({tot / 3600:.4f} h), {len(cnt)} patients: {', '.join(f'sub-{s} ({n})' for s, n in sorted(cnt.items()))}.
Each source .mat is one 10-min block (1,200,000-1,200,001 samples at 2000 Hz). Per the paper, blocks are interictal iEEG
with predominantly large-amplitude delta slow waves of NREM sleep, selected from the first or second night after implantation
(task label `sleep`). Recorded with a Nihon Kohden JE-120 system (0.1-600 Hz); UCLA recordings referenced to a scalp
electrode at Fz, TJU recordings to a white-matter contact. Of the paper's 46 patients, only these {len(cnt)} are in the release.
`run-NN` = the block number in the source file name (`scans.tsv` gives the source file for every recording).

## Conversion
Values are written as BrainVision IEEE float32 in microvolts. The release stores float64 values that are not on the Nihon
Kohden 16-bit grid, so the float32 cast is the only change (max relative error < 1e-6, checked by MNE read-back per file).
IO015J and IO022J files are in volts in the release and were scaled to microvolts. The last row of the 6529724 files,
labelled "EDF Annotations" (EDF+ annotation bytes cast to numbers), is not a signal and was dropped; no events are provided.
Labels: "POL "/"EEG " prefixes and "-Ref" suffixes removed. Contacts are SEEG (group = electrode letters). ECG/EMG/EOG,
scalp EEG (10-20 names without a same-named depth electrode), and Nihon Kohden auxiliary or default-labelled inputs
(DC, SpO2, EtCO2, pulse, BP, E, C##/D## input numbers, numeric or empty labels) are typed accordingly (MISC with a
description); channels that are flat in a file are marked bad. Contact coordinates are not part of this release
(see the authors' separate record doi:10.5281/zenodo.6451900); electrodes.tsv lists contact names only.

## sourcedata/zenodo/
Zenodo record metadata of both records and the md5 verification of the 49 downloaded files.

## Ethics
{ethics[0]}
""")
    cd = os.path.join(OUT, "code"); os.makedirs(cd, exist_ok=True)
    for f in ("d1k011_convert.py", "o5c_B_common.py"):
        shutil.copyfile(os.path.join(R, "harness", f), os.path.join(cd, f))
    bidsignore(OUT, ["sourcedata/", "code/"])
    pub = {"licence": "CC-BY-4.0", "n_recordings": len(recs), "hours": tot / 3600, "roundtrip_all_ok": all(r["roundtrip"]["ok"] for r in recs),
           "recordings": [{k: v for k, v in r.items() if k not in ("chan",)} for r in recs]}
    wjson_any(os.path.join(cd, "conversion_report.json"), pub)
    ridge(recs)
    print("FINALIZE_OK" if pub["roundtrip_all_ok"] else "FINALIZE_RT_FAIL")


if __name__ == "__main__":
    if sys.argv[1] == "convert":
        sys.exit(mode_convert(int(sys.argv[2]) if len(sys.argv) > 2 else 4))
    mode_finalize()
