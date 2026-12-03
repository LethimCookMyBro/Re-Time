"""Re-extract the two relevant layer widths from vector rectangles in v1.0 Fig. 2."""
from pathlib import Path
import pymupdf

paper = Path("PAPER/ori-hybrid-junction/Schemoul_2026_Hybrid_Construction_v1.pdf")
with pymupdf.open(paper) as book:
    p = book[4]
    words = {w[4]: (w[0]+w[2])/2 for w in p.get_text("words") if 413<w[1]<415}
    assert {"0", "5", "10"} <= words.keys()
    scale = (words["10"]-words["0"])/10
    bands = [d["rect"] for d in p.get_drawings()
             if d["fill"] is not None and 397<d["rect"].y0<399
             and 411<d["rect"].y1<412 and d["rect"].width>1]
    rw, ld = sorted(bands, key=lambda box: box.x0)[4:6]
    assert abs(rw.x1-ld.x0) < .002
    origin = words["0"]
    vals = [(x-origin)/scale for x in (rw.x0, rw.x1, ld.x1)]
    assert max(abs(x-y) for x,y in zip(vals, (15.7,16.2,24.0))) < .004
    print(f"Fig 2 PDF page 5: x0={origin:.4f} pt; 5-m step={5*scale:.4f} pt")
    print("band edges:", ", ".join(f"{v:.6f} m" for v in vals))
    print(f"RW width={(rw.x1-rw.x0)/scale:.6f} m; L-deformation width={(ld.x1-ld.x0)/scale:.6f} m")
