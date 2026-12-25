"""Write the supplementary tables in the numbering of the Genome Biology manuscript.

The analysis scripts write the tables under their working names (S1_Table.xlsx ... S14_Table.xlsx).
This script copies them to Supplementary_Table_1.xlsx ... Supplementary_Table_15.xlsx, renames the
cross-references inside the tables to the same numbering, and writes Supplementary Table 11 from
results/benchmark_metrics_summary.json. It also copies the figures to Figure1-4.tif and
Supplementary_Fig_1-14.tif.
Usage: python src/make_supplementary_package.py results figures out_dir"""
import json, os, re, sys
import openpyxl

R, FIG, OUT = (a.rstrip("/") + "/" for a in sys.argv[1:4])
os.makedirs(OUT, exist_ok=True)
SRC = {1: FIG + "supporting_information/S1_Table.xlsx", 2: FIG + "supporting_information/S2_Table.xlsx",
       3: R + "S12_Table.xlsx", 4: FIG + "supporting_information/S3_Table.xlsx", 5: R + "S13_Table.xlsx",
       6: FIG + "supporting_information/S4_Table.xlsx", 7: FIG + "supporting_information/S5_Table.xlsx",
       8: FIG + "supporting_information/S6_Table.xlsx", 9: FIG + "supporting_information/S7_Table.xlsx",
       10: FIG + "supporting_information/S8_Table.xlsx", 12: FIG + "supporting_information/S9_Table.xlsx",
       13: FIG + "supporting_information/S10_Table.xlsx", 14: R + "S11_Table.xlsx", 15: R + "S14_Table.xlsx"}
NUM = {1: 1, 2: 2, 3: 4, 4: 6, 5: 7, 6: 8, 7: 9, 8: 10, 9: 12, 10: 13, 11: 14, 12: 3, 13: 5, 14: 15}


def relabel(s):
    s = re.sub(r"\bS(\d+) Tables?\b", lambda m: f"Supplementary Table {NUM[int(m.group(1))]}", s)
    return re.sub(r"_in_S(\d+)\b", lambda m: f"_in_Supplementary_Table_{NUM[int(m.group(1))]}", s)


for n, f in SRC.items():
    wb = openpyxl.load_workbook(f)
    for ws in wb.worksheets:
        for row in ws.iter_rows():
            for c in row:
                if isinstance(c.value, str):
                    c.value = relabel(c.value)
    wb.save(OUT + f"Supplementary_Table_{n}.xlsx")

b = json.load(open(R + "benchmark_metrics_summary.json"))["topK_comparison"]
wb = openpyxl.Workbook(); ws = wb.active; ws.title = "Supplementary Table 11"
ws.append(["Supplementary Table 11. Overlap of the prioritised pairs with the top-ranked pairs under other effect-size definitions."])
ws.append([])
ws.append(["Measure", "Overlap with the 94 prioritised pairs", "Jaccard index"])
for key, label in (("selectivity (difference in medians)", "Difference in medians (selectivity)"),
                   ("difference in means", "Difference in means"), ("Cohen's d", "Cohen's d"),
                   ("AUC (target lower)", "AUC (probability that target lineage is lower)")):
    v = b[key]; ov = v["overlap_with_prioritised"]
    ws.append([label, f"{ov} (reference)" if key.startswith("selectivity") else str(ov), f"{v['jaccard']:.2f}"])
ws.append([])
ws.append(["Top 94 pairs by each measure among pairs with q < 0.05 and target-lineage median Chronos < −1."])
wb.save(OUT + "Supplementary_Table_11.xlsx")
import shutil
FIGS = {"Figure1": "GB_Fig1", "Figure2": "Fig6", "Figure3": "Fig12", "Figure4": "Fig13",
        "Supplementary_Fig_1": "workflow_overview", "Supplementary_Fig_2": "Fig2", "Supplementary_Fig_3": "Fig4",
        "Supplementary_Fig_4": "Fig5", "Supplementary_Fig_5": "S1_Fig", "Supplementary_Fig_6": "S2_Fig",
        "Supplementary_Fig_7": "Fig7", "Supplementary_Fig_8": "S3_Fig", "Supplementary_Fig_9": "S4_Fig",
        "Supplementary_Fig_10": "S5_Fig", "Supplementary_Fig_11": "Fig8", "Supplementary_Fig_12": "Fig9",
        "Supplementary_Fig_13": "Fig10", "Supplementary_Fig_14": "Fig11"}
for new, old in FIGS.items():
    shutil.copyfile(FIG + old + ".tif", OUT + new + ".tif")
print("written", OUT)
