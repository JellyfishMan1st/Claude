"""Inject the exported graph data into the page template."""
from pathlib import Path
here = Path(__file__).parent
data = (here.parent / "data" / "page_data.json").read_text()
html = (here / "template.html").read_text().replace("__DATA__", data)
(here / "index.html").write_text(html)
print(len(html), "bytes")
