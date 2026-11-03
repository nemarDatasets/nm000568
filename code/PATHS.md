# Absolute paths in `code/` (close-out, 3 Nov 2026)

The conversion scripts were run on Voyager (SDSC) inside Kubernetes Jobs and keep the paths of that environment. They are listed here instead of being edited, so the scripts stay exactly as run. To re-run a script, replace each path with the location named in the last column.

| file | line | path as written | what it is / what to use |
|---|---|---|---|
| `code/d1k011_convert.py` | 14 | `/voyager/ceph/groups/sdp190/bpinto/ieeg-nemar-20261005` | campaign root on Voyager (`$R`/`W`); replace with your own working directory |
| `code/fix_20261017_io015j.py` | 13 | `/voyager/ceph/groups/sdp190/bpinto/ieeg-nemar-20261005` | campaign root on Voyager (`$R`/`W`); replace with your own working directory |
| `code/o5c_B_common.py` | 12 | `/voyager/ceph/groups/sdp190/bpinto/ieeg-nemar-20261005` | campaign root on Voyager (`$R`/`W`); replace with your own working directory |
| `code/b3w3_common.py` | 5 | `/voyager/ceph/groups/sdp190/bpinto/ieeg-nemar-20261005` | campaign root on Voyager (`$R`/`W`); replace with your own working directory |
