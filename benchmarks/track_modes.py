"""Continue each n's reference eigenmode on the common physical r,m domain.

python -B benchmarks/track_modes.py results/mode-tracking --csv results/mode-tracking/branches.csv
"""
import argparse
import csv
import os
from pathlib import Path

if __name__ == "__main__":
    for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[name] = "1"

import numpy as np
from mode_sweep import Case, paths, beer, compute


def load(folder, case):
    with np.load(folder / (case.key()+".npz")) as f:
        data = dict(f)
    if int(data["n"]) != case.n or int(data["p"]) != case.p or int(data["nr"]) != case.nr:
        raise ValueError("checkpoint and case disagree")
    data["windows"] = 0 if data["full"] else 1
    for suffix in (".follow.npz", ".predict.npz"):
        extra = folder / (case.key()+suffix)
        if data["full"] or not extra.exists():
            continue
        with np.load(extra) as other:
            for key in ("m", "r", "widths"):
                np.testing.assert_array_equal(data[key], other[key])
            dist = abs(other["lam"][:,None] - data["lam"][None,:])
            new = np.min(dist, axis=1) > 1.e-8
            vals = np.r_[data["lam"], other["lam"][new]]
            order = np.argsort(-vals.real)
            for key in ("lam", "states", "phi", "residual"):
                combined = np.concatenate((data[key], other[key][..., new]), axis=-1)
                data[key] = combined[..., order]
            data["windows"] += 1
            data["count"] = len(vals)
    return data


def bases(d, r):
    return [beer.hermite_block(r, center, w, int(d["p"]))[0]
            for center, w in zip(d["r"], d["widths"], strict=True)]


def overlaps(a, b):
    """Absolute normalized complex overlaps. Missing harmonics are zero.

    S_pq = integral(W_p^a W_q^b r dr). The union is used for both norms.
    The two cases can have different p, widths, radial grids and m bands.
    """
    if a["n"] != b["n"]:
        raise ValueError("different n")
    r = np.linspace(1/1536, 1., 1536)
    dr = r / 1536
    dr[[0, -1]] *= .5
    A, B = bases(a, r), bases(b, r)
    i, j = np.intersect1d(a["m"], b["m"], return_indices=True)[1:]
    for grid in (A, B):
        if max(np.max(abs((w*dr)@w.T - np.eye(len(w)))) for w in grid) > 2e-7:
            raise ArithmeticError("inaccurate norm on comparison grid")
    gram = np.stack([(A[ii]*dr)@B[jj].T for ii, jj in zip(i, j, strict=True)])

    def inner(key):
        def fields(d):
            y = d[key].reshape(-1, len(d["m"]), int(d["p"]), len(d["lam"]))
            norm = np.linalg.norm(y.reshape(-1, y.shape[-1]), axis=0)
            if np.any(norm < 1.e-14):
                raise ValueError("cannot match a zero field")
            return y/norm
        x, y = fields(a), fields(b)
        # Apply the cross-Gram block only to matching m. Each field uses
        # the same complex phase, preserving relative phases of the four fields.
        z = np.einsum("mpq,fmqk->fmpk", gram, y[:, j], optimize=True)
        cross = x[:, i].reshape(-1, x.shape[-1]).conj().T @ z.reshape(-1, z.shape[-1])
        return np.minimum(1., abs(cross))
    return inner("phi"), inner("states")


def match(a, previous, b):
    pot, state = overlaps(a, b)
    score = .5*(pot+state)
    order = np.argsort(-score[previous])
    pick = order[0]
    gap = score[previous, pick] - score[previous, order[1]]
    back = score[:, pick].argmax() == previous
    sim_phi, sim_state = pot[previous, pick], state[previous, pick]
    good = min(sim_phi, sim_state) >= .75 and gap >= .05 and back
    return pick, dict(step_phi=sim_phi, step_state=sim_state, margin=gap,
                      mutual=int(back), pair_ok=int(good), alt_gamma=b["lam"][order[1]].real)


def diagnostics(d, k):
    coeff = d["phi"][:, k].reshape(len(d["m"]), int(d["p"]))
    energy = abs(coeff)**2
    energy /= energy.sum()
    band = energy.sum(axis=1)
    return dict(last_p=energy[:, -1].sum(), tail_two_p=energy[:, -2:].sum(),
                low_m=band[0], high_m=band[-1], peak_m=d["m"][band.argmax()])


def row(case, path, d, k, confirmed, record, anchor, bridge=False):
    v = d["lam"]
    if anchor is d:
        p, f, ref_pick = 1., 1., 0
    else:
        pmat, fmat = overlaps(anchor, d)
        p, f = pmat[0, k], fmat[0, k]
        ref_pick = np.argmax(pmat[0]+fmat[0])
    return dict(n=case.n, path=path, p=case.p, width=case.width, nr=case.nr,
                m_min=d["m"][0], m_max=d["m"][-1], low=case.low, high=case.high,
                effective_min=d["widths"].min(), effective_max=d["widths"].max(),
                full=int(d["full"]), windows=d["windows"], dimension=int(d["dim"]), solved=int(d["count"]),
                candidates=len(v), gamma_lead=v[0].real, imag_lead=v[0].imag,
                gamma_track=v[k].real if confirmed else np.nan,
                imag_track=v[k].imag if confirmed else np.nan,
                candidate_gamma=v[k].real, candidate_imag=v[k].imag, rank_in_kept=k+1,
                ref_phi=p, ref_state=f, direct_gamma=v[ref_pick].real, direct_same=int(k==ref_pick),
                bridge=int(bridge), confirmed=int(confirmed), **record,
                separation=np.min(abs(np.delete(v,k)-v[k])), lead_residual=d["residual"][0],
                residual=d["residual"][k], gram=float(d["gram"]), **diagnostics(d,k))


def trace(folder, n, *, partial=False, extend=False):
    ref = Case(n)
    anchor = load(folder, ref)
    initial = dict(step_phi=1., step_state=1., margin=np.nan, mutual=1, pair_ok=1,
                   alt_gamma=anchor["lam"][1].real)
    yield row(ref, "ref", anchor, 0, True, initial, anchor)
    groups = paths(n)
    # Independently follow the highest-p leader back towards p=11.
    groups["reverse"] = list(reversed(groups["p+"]))
    for name, steps in groups.items():
        if partial and not (folder / (steps[0].key()+".npz")).exists():
            continue
        base = anchor if steps[0]==ref else load(folder, steps[0])
        if steps[0] != ref and name != "w21+":
            label = "ref21" if name == "w21-" else "reverse-ref"
            yield row(steps[0], label, base, 0, True, initial | {
                "alt_gamma":base["lam"][1].real}, base)
        a, k, confirmed = base, 0, True
        earlier = None
        for c in steps[1:]:
            if partial and not (folder / (c.key()+".npz")).exists():
                break
            d = load(folder, c)
            if name.startswith(("p", "lower", "upper", "reverse")):
                i, j = np.intersect1d(a["m"], d["m"], return_indices=True)[1:]
                for key in ("r", "widths"):
                    np.testing.assert_array_equal(a[key][i], d[key][j])
            if name.startswith(("p", "w", "reverse")):
                np.testing.assert_array_equal(a["m"], d["m"])
            chosen, pair = match(a, k, d)
            if extend and name=="p+" and confirmed and d["windows"]==1:
                # Avoid dropping a damped branch just because it leaves the
                # original ITG search window. Keep both candidate sets.
                radius = np.max(abs(d["lam"]-d["center"]))
                if abs(a["lam"][k]-d["center"]) >= .70*radius or not pair["pair_ok"]:
                    compute(c, folder/(c.key()+".follow.npz"), center=a["lam"][k], k=16)
                    d = load(folder, c)
                    chosen, pair = match(a, k, d)
            if (extend and name=="p+" and confirmed and d["windows"]==2 and
                    not pair["pair_ok"] and earlier is not None):
                # In the damped spectrum an entire local window can be
                # narrower than a single step of eigenvalue motion.
                prev, idx = earlier
                predicted = 2*a["lam"][k] - prev["lam"][idx]
                compute(c, folder/(c.key()+".predict.npz"), center=predicted, k=16)
                d = load(folder, c)
                chosen, pair = match(a, k, d)
            # A narrow margin alone may be resolved by an independent match
            # spanning two steps. Never repair a failed reciprocal or low overlap.
            bridge = False
            if (confirmed and earlier is not None and pair["mutual"] and
                    min(pair["step_phi"], pair["step_state"]) >= .75 and pair["margin"] < .05):
                other, check = match(*earlier, d)
                bridge = other == chosen and bool(check["pair_ok"])
            confirmed = confirmed and (bool(pair["pair_ok"]) or bridge)
            yield row(c, name, d, chosen, confirmed, pair, base, bridge)
            earlier = a, k
            a, k = d, chosen


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--n", type=int, nargs="+", default=[5, 15, 24, 28])
    parser.add_argument("--partial", action="store_true", help="show completed prefixes only")
    parser.add_argument("--extend", action="store_true", help="follow near-boundary P candidates with a second shift")
    parser.add_argument("--csv", type=Path)
    args = parser.parse_args()
    rows = [r for n in args.n for r in trace(args.folder, n, partial=args.partial, extend=args.extend)]
    for r in rows:
        print("{n:2d} {path:6} {p:2d} {width:3g} {m_min:2d}..{m_max:2d} "
              "{gamma_lead:.5f} {gamma_track:.5f} {imag_track:.5f} "
              "{step_phi:.3f} {step_state:.3f} {ref_phi:.3f} "
              "{margin:5.3f} {mutual} {confirmed} {full}".format(**r))
    if args.csv:
        with args.csv.open("w", encoding="utf-8", newline="") as fp:
            out = csv.DictWriter(fp, fieldnames=list(rows[0]), lineterminator="\n")
            out.writeheader()
            out.writerows(rows)


if __name__ == "__main__":
    main()
