# combine_go_day2_3AB.py -- written by Claude (AI)
# Puts the Day 2 GO dotplots (up-regulated and down-regulated) side by side in one png,
# with the panel titles "3A. Up-regulated genes" and "3B. Down-regulated genes"
# (same figure as GO_dotplot_day0_day2_up_down_combined.png, where they were C1 / C2).
# Each panel keeps its original scale (no resizing), so the text size is the same in both.
# White margins around each plot are trimmed first.
from PIL import Image, ImageDraw, ImageFont, ImageChops

d = "figures/"
panels = [("GO_dotplot_day0_day2_up.png", "3A. Up-regulated genes"),
          ("GO_dotplot_day0_day2_down.png", "3B. Down-regulated genes")]

def trim(im, pad=40):
    bg = Image.new("RGB", im.size, (255, 255, 255))
    box = ImageChops.difference(im, bg).getbbox()
    x0, y0, x1, y1 = box
    return im.crop((max(x0 - pad, 0), max(y0 - pad, 0), min(x1 + pad, im.width), min(y1 + pad, im.height)))

ims = [trim(Image.open(d + f).convert("RGB")) for f, _ in panels]
font = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", 90)
label_h, gap = 170, 80
W = sum(im.width for im in ims) + gap * (len(ims) - 1)
H = max(im.height for im in ims) + label_h
out = Image.new("RGB", (W, H), (255, 255, 255))
draw = ImageDraw.Draw(out)
x = 0
for im, (_, label) in zip(ims, panels):
    draw.text((x + 40, 40), label, font=font, fill=(0, 0, 0))
    out.paste(im, (x, label_h))
    x += im.width + gap
out.save(d + "GO_dotplot_day0_day2_3AB.png", dpi=(300, 300))
print("panel sizes:", [im.size for im in ims], "output size:", out.size)
