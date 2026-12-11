# combine_go_day2_vs_day3.py -- written by Claude (AI)
# Figure 4: GO enrichment of genes that differ between Day 3 and Day 2.
# 4A = genes higher on Day 3 (up-regulated): no GO term passed the cut-off, so the panel states that.
# 4B = genes lower on Day 3 (down-regulated): the dotplot from go_day2_vs_day3.R.
from PIL import Image, ImageDraw, ImageFont

d = "figures/"
bold = "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"
regular = "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"
label_font = ImageFont.truetype(bold, 90)
big = ImageFont.truetype(bold, 100)
small = ImageFont.truetype(regular, 72)

b = Image.open(d + "GO_dotplot_day2_day3_lower_on_day3.png").convert("RGB")
label_h, gap, a_w = 170, 80, 2000
W, H = a_w + gap + b.width, b.height + label_h
out = Image.new("RGB", (W, H), (255, 255, 255))
draw = ImageDraw.Draw(out)

# panel 4A (no enriched terms)
draw.text((40, 40), "Figure 4A. Up-regulated genes", font=label_font, fill=(0, 0, 0))
draw.rectangle([40, label_h + 40, a_w - 40, H - 40], outline=(150, 150, 150), width=6)
lines = [("No enriched GO terms", big),
         ("156 genes higher on Day 3", small),
         ("than on Day 2", small)]
y = label_h + (H - label_h) // 2 - 160
for text, f in lines:
    w = draw.textbbox((0, 0), text, font=f)[2]
    draw.text(((a_w - w) // 2, y), text, font=f, fill=(60, 60, 60))
    y += 140

# panel 4B (dotplot)
x_b = a_w + gap
draw.text((x_b + 40, 40), "Figure 4B. Down-regulated genes", font=label_font, fill=(0, 0, 0))
out.paste(b, (x_b, label_h))

out.save(d + "GO_dotplot_day2_day3_Figure4AB.png", dpi=(300, 300))
print("size", out.size)
print("label widths", [draw.textbbox((0, 0), t, font=label_font)[2] for t in ["Figure 4A. Up-regulated genes", "Figure 4B. Down-regulated genes"]], "panel widths", a_w, b.width)
print("4A text widths", [draw.textbbox((0, 0), t, font=f)[2] for t, f in lines])
