"""Straight traces through the candidate position and the local rate of anomalous neighbors."""

from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.spatial import cKDTree

from science import OUT, PAIRS, jwrite, plates

# Paired, opposite arms. All sampled offsets deliberately exclude the source core.
angle = np.deg2rad(np.arange(0, 180, 3))[:, None, None, None]
arm = np.array([-1, 1])[None, :, None, None]
radius = np.arange(14, 48)[None, None, :, None]
normal = np.array([-6, 0, 6])[None, None, None, :]
DX = np.rint(arm * radius * np.cos(angle) - normal * np.sin(angle)).astype(int)
DY = np.rint(arm * radius * np.sin(angle) + normal * np.cos(angle)).astype(int)


def traces(p, raw):
    result = []
    for start in range(0, len(raw), 64):
        x, y = np.rint(raw[start : start + 64]).astype(int).T
        values = p.hdu.data[
            y[:, None, None, None, None] + DY, x[:, None, None, None, None] + DX
        ].astype("f4")
        values *= -p.hdu.header.get("BSCALE", 1.0)
        sample = values[:, ::4, :, :, 1].reshape(len(x), -1)
        med = np.median(sample, axis=1)
        noise = np.maximum(1, 1.4826 * np.median(abs(sample - med[:, None]), axis=1))
        diff = (values[..., 1] - 0.5 * (values[..., 0] + values[..., 2])) / noise[
            :, None, None, None
        ]
        arms = np.clip(diff, -3, 3).mean(axis=-1)
        # A short isolated neighbor on only one side cannot by itself generate a large score.
        bright = arms.min(2)
        dark = (-arms).min(2)
        scores = np.maximum(bright, dark)
        direction = scores.argmax(1)
        result.append(
            np.c_[
                scores.max(1),
                3 * direction,
                np.where(
                    bright[np.arange(len(x)), direction] > dark[np.arange(len(x)), direction], 1, -1
                ),
            ]
        )
    return np.concatenate(result)


def run(pair):
    with plates(pair) as ps:
        for p, other in [ps, ps[::-1]]:
            n = p.scan.plate
            name = f"{n}-{other.scan.plate}"
            ctl = np.load(OUT / f"profile-controls-{n}.npz")
            ref = np.load(OUT / f"profiles-{n}.npz")
            ids = ref["ids"]
            candidates = p.raw[ids]
            controls = p.raw[ctl["ids"]]
            # Local counts of other unmatched detections help audit crowded defects.
            unmatched = np.load(OUT / f"oneway-{name}.npz")
            density = cKDTree(p.raw[unmatched["ids"]]).query_ball_point(
                np.vstack((candidates, controls)), 100, return_length=True, workers=2
            )
            density[: len(ids)] -= 1
            test = ctl["test"]
            fit = ctl["calibration"]
            stats = traces(p, np.vstack((candidates, controls)))
            v, control = stats[: len(ids)], stats[len(ids) :]
            cut = np.percentile(control[fit, 0], 99.5)
            high = np.percentile(density[len(ids) :][fit], 99.5)
            trace = v[:, 0] > cut
            crowd = density[: len(ids)] > high
            suspicious = trace | crowd
            test_bad = (control[test, 0] > cut) | (density[len(ids) :][test] > high)
            inj = np.load(OUT / f"injections-{n}.npz")["values"]
            plant = inj[:, 8].astype(bool)
            flags = np.zeros(len(inj), bool)
            local_count = cKDTree(p.raw[unmatched["ids"]]).query_ball_point(
                inj[plant, :2], 100, return_length=True
            )
            flags[plant] = (traces(p, inj[plant, :2])[:, 0] > cut) | (local_count > high)
            np.savez_compressed(
                OUT / f"environment-{n}.npz",
                ids=ids,
                metrics=v,
                neighbors=density[: len(ids)],
                controls=control,
                control_counts=density[len(ids) :],
                suspect=suspicious,
                cut=cut,
                high=high,
                injection_flags=flags,
            )
            info = dict(
                plate=n,
                test=len(test_bad),
                false_veto=int(test_bad.sum()),
                trace_cut=float(cut),
                count_cut=float(high),
                lines=int(trace.sum()),
                clusters=int(crowd.sum()),
                either=int(suspicious.sum()),
                psf95_lost=int((ref["passed"] & suspicious).sum()),
                typical_lost=int(((ref["score"] <= ref["limits"][:, 0]) & suspicious).sum()),
            )
            jwrite(OUT / f"environment-{n}.json", info)
            print(info, flush=True)


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=2) as pool:
        list(pool.map(run, PAIRS))
