#!/usr/bin/env python
"""Compare the published (pydeface'd) T1w A with the re-converted undefaced T1w B of the same subject.
pydeface multiplies by a (resampled, partly fractional) face mask and re-saves with new int16 scaling, so the
whole image changes slightly; this separates the face removal from the global rescale/quantization.
TSV columns: sub same_shape same_affine n_vox n_zeroed(A==0,B!=0) n_partial(A!=0,|A-B|>1) median_ratio(A/B)
             p99_absdiff_rest(A!=0, |A-B|<=1) B_max"""
import sys, numpy as np, nibabel as nib
sub, defaced, undefaced = sys.argv[1:4]
a = nib.load(defaced); b = nib.load(undefaced)
A = a.get_fdata(dtype=np.float32); B = b.get_fdata(dtype=np.float32)
same_shape = A.shape == B.shape
same_aff = bool(np.allclose(a.affine, b.affine, atol=1e-5))
if not same_shape:
    print(f'{sub}\t{same_shape}\t{same_aff}\tNA\tNA\tNA\tNA\tNA\tNA'); sys.exit(0)
d = np.abs(A - B)
zeroed = (A == 0) & (B != 0)
partial = (A != 0) & (d > 1)
rest = (A != 0) & (d <= 1)
ok = (A != 0) & (B > 50)
ratio = float(np.median(A[ok] / B[ok]))
print(f'{sub}\t{same_shape}\t{same_aff}\t{A.size}\t{int(zeroed.sum())}\t{int(partial.sum())}\t{ratio:.6f}\t'
      f'{float(np.percentile(d[rest], 99)):.4f}\t{float(B.max()):.0f}')
