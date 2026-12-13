"""Build the stand-alone paper, checking the final pass for unresolved references."""
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

root = Path(__file__).resolve().parent
destination = root / "output" / "pdf"
destination.mkdir(parents=True, exist_ok=True)
name = "gibbs_entropy"
with tempfile.TemporaryDirectory(dir=root) as work:
    for _ in range(3):
        build = subprocess.run(
            ["xelatex", "-no-shell-escape", "-halt-on-error",
             "-interaction=nonstopmode", "-file-line-error",
             "-output-directory=" + Path(work).name, name + ".tex"],
            cwd=root, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if build.returncode:
            print(build.stdout.decode("utf-8", "replace")[-3000:])
            raise SystemExit(build.returncode)
    log = (Path(work) / (name + ".log")).read_text(encoding="utf-8", errors="replace")
    errors = re.findall(r"(?m)^.*(?:Overfull|Missing character|Package fontspec Warning:|LaTeX Warning:|LaTeX Font Warning:|undefined references|multiply defined|Package hyperref Warning:|destination with the same identifier).*$",log)
    if errors:
        raise RuntimeError("\n".join(errors))
    shutil.copyfile(Path(work) / (name + ".pdf"), destination / (name + ".pdf"))
    print("Built", destination / (name + ".pdf"))
