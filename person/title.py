#!/usr/bin/env python3
"""The words in a film:   python person/title.py WIDTH HEIGHT FOLDER
title.png lies over the first picture for three seconds and darkens it; line.png stays small in the lower corner to the end, so that a piece cut out of the film says it too."""
import sys
from PIL import Image, ImageDraw, ImageFont

SAYS = ("Computed. Nothing here was built.", "This walk has passed no test.")


def main(w, h, out):
    t = Image.new("RGBA", (w, h), (8, 9, 11, 172))
    d = ImageDraw.Draw(t)
    f = ImageFont.load_default(size=h * .062)
    for i, s in enumerate(SAYS):
        d.text((w * .07, h * (.42 + .095 * i)), s, font=f, fill=(255, 255, 255, 255))
    t.save(out + "/title.png")
    t = Image.new("RGBA", (w, h), (0, 0, 0, 0))
    d = ImageDraw.Draw(t)
    f = ImageFont.load_default(size=max(11, h * .021))
    s = " ".join(SAYS)
    x, y, a, b = d.textbbox((w * .018, h * .957), s, font=f)
    p = h * .008
    d.rounded_rectangle((x - p, y - p, a + p, b + p), p, fill=(8, 9, 11, 120))
    d.text((w * .018, h * .957), s, font=f, fill=(255, 255, 255, 235))
    t.save(out + "/line.png")


main(int(sys.argv[1]), int(sys.argv[2]), sys.argv[3])
