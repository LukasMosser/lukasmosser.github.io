"""Compare homogeneous planar runs with the independent axisymmetric reference.
usage: compare_radial.py ref.npz run1.npz [run2.npz ...]"""
import sys, numpy as np
ref = np.load(sys.argv[1])
tr = ref["t"]
cols = {"R": None, "w(0)": 0, "w(r=10)": 1, "w(r=20)": 2, "p(r=10)": 1, "p(r=20)": 2}
for f in sys.argv[2:]:
    d = np.load(f, allow_pickle=True)
    ht = d["hist_t"]
    dims = d["dims"]
    print(f"== {f}")
    print("   t     R_ref   errR%  hbot% htop% L%  | w0_ref(mm) err% | w10 err% | w20 err% | pnet10_ref(MPa) err% | pnet20 err%")
    for t in [30, 60, 120, 300, 600, 900, 1200]:
        k = np.argmin(abs(tr - t)); j = np.argmin(abs(ht - t)); jd = np.argmin(abs(dims[:, 0] - t))
        R = ref["R"][k]
        e = lambda a, b: (a / b - 1) * 100 if b != 0 else np.nan
        w = d["hist_w"][j]; p = d["hist_p"][j] - 10e6
        # P01 (0,0)  P04 (0,-10)  P03 (0,20) ; P02 (20,0) also r=20
        print(f"{t:6.0f} {R:7.3f} {e(dims[jd,2],R):6.2f} {e(dims[jd,1],R):5.2f} {e(dims[jd,2],R):5.2f} {e(dims[jd,3],R):5.2f}"
              f" | {ref['w0'][k]*1e3:.5f} {e(w[0],ref['w0'][k]):6.2f} | {e(w[3],ref['W'][k,1]):6.2f} |"
              f" {e(0.5*(w[2]+w[1]),ref['W'][k,2]):6.2f} | {ref['P'][k,1]/1e6:.5f} {e(p[3],ref['P'][k,1]):6.2f} | {e(0.5*(p[2]+p[1]),ref['P'][k,2]):6.2f}")
