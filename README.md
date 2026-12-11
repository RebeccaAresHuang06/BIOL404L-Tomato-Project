# BIOL 404L Tomato Project

Authors: Rebecca Huang, Annie Yan

## AI Use Disclosure
Following the BIOL 404L AI policy, this table lists the code that was generated or changed by AI. AI tool: Claude (Anthropic).

| File | Lines | What the AI did |
|---|---|---|
| `scripts/Tomato_Project_Rebecca.R` | 12–13, 19 | Changed file paths to Rebecca's computer |
| | 15 | Changed `select()` to `AnnotationDbi::select()` (dplyr also has `select()`) |
| | 45 | Re-added the missing `rlog()` line, copied from the instructor's diff-gene-expression lab |
| | 109, 146, 174, 202 | Create the `figures` folder and save the volcano plots |
| | 138, 166, 194 | Removed `xlim(-2, 2)`, which dropped genes with \|log2FC\| > 2 from the volcano plots |
| | 204–246 | Normalized-count heatmap and saving results: adapted from the instructor's dge-wrap-up-viz lab to the tomato data (lines 206 and 233–236 newly written) |
| | 248–414 | GO enrichment: adapted from the instructor's dge-wrap-up-viz lab to the tomato data (OrgDb AH119847, SYMBOL keys, each day and up/down sets); lines 261–270 newly written |
| | 416–423 | Count GO terms for each set |
| | 425–436 | GO network plots: code from the instructor's lab (Step 12), run by the AI; lines 428, 432 and 436 (saving) newly written |
| | 438–485 | NLR table and NLR heatmap |
| `scripts/day2_vs_day3.R` | whole file | Written by AI |
| `scripts/go_day2_vs_day3.R` | whole file | Written by AI |
| `scripts/nlr_domain_scan.py` | whole file | Written by AI. The scan was first run step by step during the analysis; this file repeats those steps and reproduces `results/NLR_domain_scan.tsv` |
| `scripts/combine_go_day2.py`, `combine_go_day2_3AB.py`, `label_go_day2_vs_day3.py`, `combine_go_day2_vs_day3.py` | whole files | Written by AI |

All of this code was run; its outputs are in `results/` and `figures/`. Figures that only repeat a panel of a combined figure were not kept in `figures/`.
