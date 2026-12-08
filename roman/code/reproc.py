# Reprocess Roman WFI level-1 (uncal) images to level 2 with jump detection in the ramp fit switched OFF.
# Usage: reproc.py <uncal.asdf> [more ...]   -> ~/roman/recal/<name>_nojump_cal.asdf
import os, sys, time
os.environ.setdefault("CRDS_SERVER_URL", "https://roman-crds.stsci.edu"); os.environ.setdefault("CRDS_PATH", os.path.expanduser("~/roman/crds"))
from romancal.pipeline import ExposurePipeline
out = os.path.expanduser("~/roman/recal/"); os.makedirs(out, exist_ok=True)
for f in sys.argv[1:]:
    name = os.path.basename(f).replace("_uncal.asdf", "_nojump_cal.asdf")
    if os.path.exists(out + name): continue
    t = time.time()
    r = ExposurePipeline.call(f, steps={"rampfit": {"use_ramp_jump_detection": False}, "source_catalog": {"skip": True}, "tweakreg": {"skip": True}})
    m = r[0] if isinstance(r, (list, tuple)) else r
    try:
        m = list(r)[0] if not hasattr(m, "data") else m
    except Exception:
        pass
    m.save(out + name); print("DONE", name, "%.0f s" % (time.time() - t), flush=True)
