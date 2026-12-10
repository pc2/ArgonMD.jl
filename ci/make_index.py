"""Write a minimal index.html for the GitLab Pages site.

Usage: python3 ci/make_index.py <public-dir>
"""

import sys
from pathlib import Path

public = Path(sys.argv[1])
pngs = sorted(p.name for p in public.glob("*.png"))
items = "\n".join(
    f'<li><a href="{name}"><img src="{name}" style="max-width:640px"></a></li>'
    for name in pngs
)
html = f"""<!DOCTYPE html>
<html>
<head><meta charset="utf-8"><title>ArgonMD.jl benchmark results</title></head>
<body>
<h1>ArgonMD.jl benchmark results</h1>
<ul>
<li><a href="summary.csv">summary.csv</a></li>
<li><a href="benchmark-logs/">raw benchmark logs</a></li>
</ul>
<ul>
{items}
</ul>
</body>
</html>
"""
(public / "index.html").write_text(html)
print(f"wrote {public / 'index.html'} with {len(pngs)} figures")
