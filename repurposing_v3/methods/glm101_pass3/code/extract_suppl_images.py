# Extract the embedded images of the GLM101 supplement mmc1.pdf (read only; untrusted input).
import sys, hashlib, pathlib
from pypdf import PdfReader
src, out = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
r = PdfReader(str(src))
for pi, page in enumerate(r.pages, 1):
    for ii, img in enumerate(page.images, 1):
        p = out / f"mmc1_p{pi}_img{ii}{pathlib.Path(img.name).suffix or '.png'}"
        p.write_bytes(img.data)
        print(p.name, len(img.data), hashlib.sha256(img.data).hexdigest()[:16], img.image.size)
