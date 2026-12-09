"""Production FE runs for the HFB6 layered correction (modal FE).
Usage: run_fe25d.py hfe out.npz [zlo zhi nrec Lx]"""
import sys, time, numpy as np
sys.path.insert(0, '/home/user/lukasmosser.github.io/hfb6/src')
from fe25d import ModalFE, cell_kernel
from fe_layered import graded_axis

H = 10.0
LAYERS = [(-1e9, -H/2, 15e9, 0.18), (-H/2, H/2, 25e9, 0.20), (H/2, 1e9, 50e9, 0.25)]
hfe = float(sys.argv[1]); out = sys.argv[2]
zlo, zhi, nrec, Lx, h = -70.0, 60.0, 121, 400.0, 1.0
if len(sys.argv) > 3:
    zlo, zhi, nrec, Lx = float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6])
if len(sys.argv) > 7:
    h = float(sys.argv[7])
nzc = int(round((zhi - zlo) / h))
zc_cells = zlo + (np.arange(nzc) + 0.5) * h
r = int(round(h / hfe))
core = zlo + hfe * np.arange(-4 * r, nzc * r + 4 * r + 1)
if r == 1: core = core + 0.5 * h
zs = np.concatenate([-graded_axis(-core[::-1], hfe, 1000, 1.3)[::-1][:-len(core)], graded_axis(core, hfe, 1000, 1.3)])
ys = graded_axis(np.arange(0, 3*hfe + hfe/2, hfe), hfe, 1000, 1.3)
print('h', h, 'cells z', nzc, '2D mesh', len(ys), 'x', len(zs), 'modes', int(Lx/hfe)+1, flush=True)
configs = {'layered': LAYERS}
for (a, b, E, nu) in LAYERS:
    configs[f'hom_E{E/1e9:g}_nu{nu:g}'] = [(-1e9, 1e9, E, nu)]
res = dict(zc=zc_cells, h=h, hfe=hfe, Lx=Lx, layers=np.array([l[2:] for l in LAYERS]), H=H)
for name, lay in configs.items():
    t0 = time.time()
    m = ModalFE(hfe, Lx, ys, zs, lay)
    res[name] = cell_kernel(m, h, zc_cells, nrec)
    np.savez(out, **res)
    print(name, 'done', round(time.time()-t0, 1), 's', flush=True)
