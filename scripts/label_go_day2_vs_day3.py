# label_go_day2_vs_day3.py -- written by Claude (AI)
# Adds a "Figure 4" label above the Day 3 vs Day 2 GO dotplot (genes lower on Day 3).
# Genes higher on Day 3 had no enriched GO terms, so there is only one panel.
from PIL import Image, ImageDraw, ImageFont

d = "figures/"
im = Image.open(d + "GO_dotplot_day2_day3_lower_on_day3.png").convert("RGB")
font = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", 90)
label = "Figure 4. Lower on Day 3 than Day 2"
label_h = 170
out = Image.new("RGB", (im.width, im.height + label_h), (255, 255, 255))
draw = ImageDraw.Draw(out)
draw.text((40, 40), label, font=font, fill=(0, 0, 0))
out.paste(im, (0, label_h))
out.save(d + "GO_dotplot_day2_day3_Figure4.png", dpi=(300, 300))
print(im.size, out.size, "label width:", draw.textbbox((0, 0), label, font=font)[2])
