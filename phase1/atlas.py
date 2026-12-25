"""Build an offline viewer with six sky-aligned thumbnails per entry."""

import base64
import io
import json
from pathlib import Path

import numpy as np
from astropy.io import fits
from PIL import Image

from rescan_stamps import panels
from science import OUT
from synthesis import index, read

KEYS = """id plate compare night1_plate night2_plate ra_local dec_local snr_detect snr_other_max 
night1_snr_max night2_snr_max night1_usable night2_usable psf50 psf95 screened no_catalog isolated_repeat
rescan_scan rescan_other_scan rescan_snr_max rescan_other_snr_max rescan_usable rescan_other_usable
rescan_sep_arcsec rescan_cal_radius repeat_state repeat_other_state radius_deg coma_r local_coma_r e_r
n_fit n_test p_shape shape p_coma width_ratio closest_limit gaia_arcsec ps1_arcsec stable_shape response response_tail peak_width_ratio
four_plate_isolated psf_score psf95_limit review_p50 suspect""".split()


def encode(stack):
    arr = np.hstack(stack)
    ok = np.isfinite(arr)
    ga = np.arcsinh(arr / 3)
    # Reserve zero for unsupported pixels. The other levels use the PNG panel stretch.
    data = np.where(ok, np.clip(np.rint((ga + 0.95) * 63.5) + 1, 1, 255), 0).astype(np.uint8)
    buf = io.BytesIO()
    Image.fromarray(data).save(buf, format="PNG")
    return base64.b64encode(buf.getvalue()).decode()


def run():
    rows = read("audit")
    followup = index(read("followup"))
    output = []
    with fits.open(OUT / "stamps.fits") as first, fits.open(OUT / "rescan-stamps.fits") as second:
        for i, r in enumerate(rows):
            assert r["id"] == first["INDEX"].data["ID"][i] == second["INDEX"].data["ID"][i]
            r.update(followup[r["id"]])
            record = {k: r[k] for k in KEYS}
            record["strip"] = encode(panels(r, first, second, i))
            output.append(record)
    html = Path(__file__).with_name("atlas.html").read_text()
    (OUT / "viewer.html").write_text(
        html.replace("__DATA__", json.dumps(output, separators=(",", ":")))
    )


if __name__ == "__main__":
    run()
