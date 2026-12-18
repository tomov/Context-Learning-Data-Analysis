#!/usr/bin/env python
"""Re-convert one CON subject's T1w from DICOM exactly as BIDS/CON/code/bids_convert.py does
(same series selection, same dcm2niix flags), but WITHOUT pydeface. Diagnostic only (deface test):
the output must stay in the private work dir and never be published.
usage: convert_t1.py RAW_DICOM_DIR OUT_NII_GZ"""
import sys, os, re, glob, shutil, subprocess, tempfile, collections
import pydicom
raw, out = sys.argv[1:3]
DCM2NIIX = os.environ.get('DCM2NIIX', 'dcm2niix')
series = collections.defaultdict(list)
for f in os.listdir(raw):
    if f.endswith('.dcm'):
        series[int(f.split('.')[3])].append(f)
t1s = []
for sn in sorted(series):
    h = pydicom.dcmread(os.path.join(raw, series[sn][0]), stop_before_pixels=True)
    d = str(h.get('SeriesDescription', ''))
    if 'MEMPRAGE' in d and 'RMS' in d:
        t1s.append(sn)
assert t1s, 'no T1w series'
sn = t1s[-1]                       # bids_convert.py: "using last"
tmp = tempfile.mkdtemp(dir=os.path.dirname(out))
d = f'{tmp}/s{sn}'; os.makedirs(d)
for f in series[sn]:
    os.symlink(os.path.join(raw, f), os.path.join(d, f))
subprocess.run([DCM2NIIX, '-z', 'y', '-b', 'y', '-ba', 'y', '-f', 'out', '-o', d, d], check=True, stdout=subprocess.DEVNULL)
nii = sorted(glob.glob(f'{d}/out*.nii.gz'))
assert len(nii) == 1, nii
shutil.move(nii[0], out)
shutil.rmtree(tmp)
print(f'T1w series {sn} (of {t1s}) -> {out}')
