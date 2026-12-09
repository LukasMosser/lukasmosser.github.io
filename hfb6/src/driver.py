"""Time-stepping driver with adaptive step size and output callbacks."""
import time
import numpy as np


def run(sim, t_end, out_times=(), callback=None, dt0=None, dt_grow=1.5, verbose=True,
        dt_max=None):
    """Advance sim to t_end.  Steps land exactly on out_times; callback(sim)
    is called after each such time (and at every step if out_times empty)."""
    out_times = sorted([t for t in out_times if t > sim.t + 1e-12])
    t_wall = time.time()
    dt_prev = dt0
    while sim.t < t_end - 1e-9:
        V = sim.front_speed() if hasattr(sim, "tipm") else 0.0
        dt = sim.cfl * sim.m.h / V if V > 0 else (dt0 or 1.0)
        if dt_prev is not None:
            dt = min(dt, dt_grow * dt_prev)
        if dt_max is not None:
            dt = min(dt, dt_max)
        target = min([t_end] + out_times)
        hit = False
        if sim.t + dt >= target - 1e-9:
            dt = target - sim.t
            hit = True
        elif sim.t + 1.5 * dt > target:
            dt = 0.5 * (target - sim.t)
        ok, hist = sim.step(dt)
        while not ok:
            sim.stats["rejected"] += 1
            dt *= 0.5
            if dt < 1e-6 * max(sim.t, 1.0):
                raise RuntimeError(f"time step collapsed at t={sim.t:.4f} s (dt={dt:.2e})")
            hit = False
            ok, hist = sim.step(dt)
        dt_prev = dt
        if verbose:
            A = (sim.chan | sim.tipm).sum()
            print(f"t={sim.t:9.3f} dt={dt:8.3f} front_its={len(hist)} active={A} "
                  f"Vmax={sim.front_speed():.3e} wall={time.time()-t_wall:.0f}s", flush=True)
        if hit and out_times and abs(sim.t - out_times[0]) < 1e-9:
            out_times.pop(0)
            if callback:
                callback(sim)
    sim.stats["wall"] = time.time() - t_wall
    return sim
