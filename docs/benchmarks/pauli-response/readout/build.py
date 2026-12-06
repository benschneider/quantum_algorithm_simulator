from pathlib import Path
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent))
import echo  # noqa: E402

d = Path(sys.argv[1]).resolve()
d.mkdir(exist_ok=True, parents=True)
echo.run.build(d, here / "worker.rs")
