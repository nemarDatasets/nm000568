#!/usr/bin/env python3
"""FIX-568 (2026-10-17), INSIDE a Voyager Job. nm000568 (d1k-011, Weiss 2022): Zenodo 6532325 IO015J_s1_block1..4.mat
are four files (different md5) whose eeg_data arrays are byte-identical (fix568_probe.py -> fix1017/probe.json verdict
ONE_RECORDING_4_COPIES). The deposit held that one recording four times as sub-IO015J_task-sleep_run-01..04.
After the shell step (git rm run-02..04, git mv run-01 -> sub-IO015J_task-sleep_*), this script:
  edit  : fixes the vhdr/vmrk file references, sub-IO015J_scans.tsv, participants.tsv/json (n_blocks), README,
          code/conversion_report.json (records, n_recordings, hours). No unit change, no new metadata values.
  rt    : round-trip: re-reads IO015J_s1_block1.mat with the converter's own load()/classify(), same scaling as the
          conversion, and compares it with MNE's read of the renamed BrainVision file (channel names, samples, values).
Usage: fix568_edit.py edit <bids> <probe.json> | fix568_edit.py rt <bids> <srcdir>"""
import csv, hashlib, io, json, os, sys

R = os.environ.get("R", "/voyager/ceph/groups/sdp190/bpinto/ieeg-nemar-20261005")
sys.path.insert(0, os.path.join(R, "harness"))
OLD = "sub-IO015J_task-sleep_run-01"
NEW = "sub-IO015J_task-sleep"
GONE = [f"sub-IO015J_task-sleep_run-{i:02d}" for i in (2, 3, 4)]


def rd(p):
    return open(p, encoding="utf-8").read()


def wr(p, s):
    with open(p, "w", encoding="utf-8", newline="") as f:
        f.write(s)


def sub_once(s, a, b, label):
    n = s.count(a)
    assert n == 1, f"{label}: expected 1 occurrence of {a!r}, found {n}"
    return s.replace(a, b)


def edit(T, probe):
    pr = json.load(open(probe))
    assert pr["verdict"] == "ONE_RECORDING_4_COPIES", pr["verdict"]
    blocks = [f"IO015J_s1_block{i}.mat" for i in (1, 2, 3, 4)]
    sha = pr["files"][blocks[0]]["eeg_data_sha256"]
    assert all(pr["files"][b]["eeg_data_sha256"] == sha for b in blocks)
    assert all(pr["files"][b]["md5_matches_zenodo"] for b in blocks)
    md5s = [pr["files"][b]["md5"] for b in blocks]
    assert len(set(md5s)) == 4
    shape = pr["files"][blocks[0]]["h5_objects"]["eeg_data"]["shape"]  # [samples, channels]
    D = os.path.join(T, "sub-IO015J", "ieeg")
    # 1. BrainVision internal references
    v = os.path.join(D, NEW + "_ieeg.vhdr"); s = rd(v)
    s = sub_once(s, f"DataFile={OLD}_ieeg.eeg", f"DataFile={NEW}_ieeg.eeg", "vhdr DataFile")
    s = sub_once(s, f"MarkerFile={OLD}_ieeg.vmrk", f"MarkerFile={NEW}_ieeg.vmrk", "vhdr MarkerFile")
    assert OLD not in s; wr(v, s)
    m = os.path.join(D, NEW + "_ieeg.vmrk"); s = rd(m)
    s = sub_once(s, f"DataFile={OLD}_ieeg.eeg", f"DataFile={NEW}_ieeg.eeg", "vmrk DataFile")
    assert OLD not in s; wr(m, s)
    # 2. scans.tsv (one row; source = block1, the file the kept recording was converted from)
    sp = os.path.join(T, "sub-IO015J", "sub-IO015J_scans.tsv")
    rows = list(csv.reader(io.StringIO(rd(sp)), delimiter="\t"))
    assert rows[0] == ["filename", "acq_time", "source_file"] and len(rows) == 5, rows
    keep = [r for r in rows[1:] if r[0] == f"ieeg/{OLD}_ieeg.vhdr"]
    assert len(keep) == 1 and keep[0][2] == "6532325/IO015J_s1_block1.mat", keep
    wr(sp, "filename\tacq_time\tsource_file\n" + f"ieeg/{NEW}_ieeg.vhdr\t{keep[0][1]}\t{keep[0][2]}\n")
    # 3. participants.tsv / .json: n_blocks counts distinct recordings
    pp = os.path.join(T, "participants.tsv"); s = rd(pp)
    s = sub_once(s, "sub-IO015J\tTJU\t4\n", "sub-IO015J\tTJU\t1\n", "participants IO015J"); wr(pp, s)
    pj = os.path.join(T, "participants.json"); s = rd(pj)
    s = sub_once(s, '"number of 10-min recording blocks of this patient in the release"',
                 '"number of distinct 10-min recording blocks of this patient in the release (sub-IO015J: the four released block files hold one identical recording, see README)"',
                 "participants.json n_blocks"); wr(pj, s)
    # 4. conversion_report.json
    from o5c_B_common import wjson_any
    cp = os.path.join(T, "code", "conversion_report.json"); rep = json.load(open(cp))
    recs = rep["recordings"]; assert len(recs) == 47
    gone = [r for r in recs if r["stem"] in GONE]; assert len(gone) == 3
    rep["recordings"] = [r for r in recs if r["stem"] not in GONE]
    k = [r for r in rep["recordings"] if r["stem"] == OLD]; assert len(k) == 1
    k[0]["stem"] = NEW; k[0]["run"] = None
    k[0]["identical_source_files"] = [f"6532325/{b}" for b in blocks]
    k[0]["note"] = (f"The four released files differ in md5 ({', '.join(md5s)}) but their eeg_data arrays are byte-identical "
                    f"(sha256 {sha}); one recording, converted once from IO015J_s1_block1.mat (correction 2026-10-17).")
    rep["n_recordings"] = len(rep["recordings"])
    rep["hours"] = sum(r["duration_s"] for r in rep["recordings"]) / 3600
    rep["roundtrip_all_ok"] = all(r["roundtrip"]["ok"] for r in rep["recordings"])
    rep["corrections"] = [{"date": "2026-10-17", "what": "sub-IO015J run-01..04 were one recording (identical eeg_data in the four "
                           "released block files); kept once as sub-IO015J_task-sleep, runs 02-04 removed", "removed": [g + "_ieeg.vhdr" for g in GONE]}]
    wjson_any(cp, rep)
    hours = rep["hours"]; n = rep["n_recordings"]
    # 5. README
    rp = os.path.join(T, "README"); s = rd(rp)
    s = sub_once(s, "47 recordings (7.8333 h), 12 patients:", f"{n} recordings ({hours:.4f} h), 12 patients:", "README count")
    s = sub_once(s, "sub-IO015J (4),", "sub-IO015J (1),", "README IO015J count")
    s = sub_once(s, "`run-NN` = the block number in the source file name (`scans.tsv` gives the source file for every recording).",
                 "`run-NN` = the block number in the source file name (`scans.tsv` gives the source file for every recording);\n"
                 "sub-IO015J has a single recording and no `run` entity (see below).", "README run rule")
    sec = ("## sub-IO015J: one recording released as four files\n"
           "Zenodo 6532325 contains IO015J_s1_block1.mat to IO015J_s1_block4.mat. The four files have different md5 checksums\n"
           f"(MATLAB v7.3/HDF5 containers), but their `eeg_data` arrays ({shape[0]:,} samples x {shape[1]} channels, float64) are\n"
           f"byte-identical (sha256 of the array bytes {sha}), so the release holds one 10-min recording of this\n"
           "patient, not four. It is included once, converted from IO015J_s1_block1.mat, as `sub-IO015J_task-sleep_ieeg`.\n"
           "Versions of this deposit before 2026-10-17 listed the same recording four times as run-01 to run-04.\n\n")
    s = sub_once(s, "## Conversion\n", sec + "## Conversion\n", "README section"); wr(rp, s)
    print(f"EDIT_OK n_recordings={n} hours={hours:.6f} eeg_data_sha256={sha}")


def rt(T, src):
    import numpy as np, mne
    import d1k011_convert as C
    fn = os.path.join(src, "IO015J_s1_block1.mat")
    x, names = C.load(fn)
    scale = 1e6 if np.nanmax(np.abs(x)) < 1.0 else 1.0
    xu = x * scale; del x
    flat = set(np.where(xu.std(1) == 0)[0].tolist())
    rows = C.classify(names, flat)
    keep = [i for i, r in enumerate(rows) if r is not None]
    rows = [rows[i] for i in keep]; xu = xu[keep]
    raw = mne.io.read_raw_brainvision(os.path.join(T, "sub-IO015J", "ieeg", NEW + "_ieeg.vhdr"), preload=True, verbose="error")
    assert raw.ch_names == [r["name"] for r in rows], "channel names differ"
    rb = raw.get_data() * 1e6
    assert rb.shape == xu.shape, (rb.shape, xu.shape)
    err = float(np.max(np.abs(rb - xu)) / max(float(np.max(np.abs(xu))), 1e-12))
    eq32 = bool(np.array_equal(rb.astype(np.float32), xu.astype(np.float32)))
    # channels.tsv rows == vhdr channels
    ch = list(csv.reader(open(os.path.join(T, "sub-IO015J", "ieeg", NEW + "_channels.tsv"), encoding="utf-8"), delimiter="\t"))
    assert [r[0] for r in ch[1:]] == raw.ch_names
    js = json.load(open(os.path.join(T, "sub-IO015J", "ieeg", NEW + "_ieeg.json")))
    dur_ok = abs(js["RecordingDuration"] - rb.shape[1] / raw.info["sfreq"]) < 1e-3
    h = hashlib.sha256()
    with open(os.path.join(T, "sub-IO015J", "ieeg", NEW + "_ieeg.eeg"), "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    res = dict(n_channels=rb.shape[0], n_samples=rb.shape[1], sfreq=raw.info["sfreq"], max_rel_err=err, equal_to_float32=eq32,
               duration_matches_json=dur_ok, eeg_sha256=h.hexdigest())
    # gate = the converter's own round-trip criterion (max_rel_err < 1e-6; all 47 original records have equal_to_float32
    # False because pybv scales to the file resolution) + the renamed .eeg must be byte-identical to the deposited run-01
    # (annex key SHA256E-s1233601028--5cd18b94...)
    res["eeg_equals_deposited_key"] = res["eeg_sha256"] == "5cd18b940cb3a84cb8ea1484d870f872f403ccf8a856da13b9e3b51e638be5e3"
    print("RT", json.dumps(res))
    ok = err < 1e-6 and dur_ok and res["eeg_equals_deposited_key"]
    print("RT_OK" if ok else "RT_FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    if sys.argv[1] == "edit":
        edit(sys.argv[2], sys.argv[3])
    else:
        sys.exit(rt(sys.argv[2], sys.argv[3]))
