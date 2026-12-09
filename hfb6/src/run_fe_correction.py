"""Compute FE plane responses for the HFB6 layered medium and homogeneous
references (one per layer's E, nu).  Output: runs/fe_hfb6_h1.npz"""
import sys, time, numpy as np
sys.path.insert(0, '/home/user/lukasmosser.github.io/hfb6/src')
from fe_layered import LayeredFE, graded_axis, plane_response

H = 10.0
LAYERS = [(-1e9, -H/2, 15e9, 0.18), (-H/2, H/2, 25e9, 0.20), (H/2, 1e9, 50e9, 0.25)]
h = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
XCORE = 64.0
ZLO, ZHI = -70.0, 60.0
FAR, RATIO = 1200.0, 1.4
out = sys.argv[2] if len(sys.argv) > 2 else f'/home/user/lukasmosser.github.io/hfb6/runs/fe_hfb6_h{h:g}.npz'

xs = graded_axis(np.arange(0, XCORE + h/2, h), h, FAR, RATIO)
zc = np.arange(ZLO + h/2, ZHI, h)
up = graded_axis(zc, h, FAR, RATIO)
dn = -graded_axis(-zc[::-1], h, FAR, RATIO)[::-1]
zs = np.concatenate([dn[:-len(zc)], up])
ys = graded_axis(np.arange(0, 3*h + h/2, h), h, FAR, RATIO)
kz = np.searchsorted(zs, zc)
assert np.allclose(zs[kz], zc)
nxc = int(round(XCORE / h)) + 1
print('mesh', len(xs), len(ys), len(zs), 'dofs', 3*len(xs)*len(ys)*len(zs), flush=True)

configs = {'layered': LAYERS}
for (zlo, zhi, E, nu) in LAYERS:
    configs[f'hom_E{E/1e9:g}_nu{nu:g}'] = [(-1e9, 1e9, E, nu)]
res = {'xs': xs, 'ys': ys, 'zs': zs, 'zc': zc, 'h': h, 'xcore_n': nxc}
for name, lay in configs.items():
    t0 = time.time()
    fe = LayeredFE(xs, ys, zs, lay)
    print(name, 'assembled', round(time.time()-t0, 1), 's; etypes', len(fe.Kes), flush=True)
    R = plane_response(fe, kz, nxc, kz)
    res[name] = R / h**2   # traction (Pa) per unit nodal opening
    del fe
    np.savez(out, **res)
    print(name, 'done', round(time.time()-t0, 1), 's', flush=True)
