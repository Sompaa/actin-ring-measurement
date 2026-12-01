# Example fields

Four fields from experiment Exp10 (plate of 13 January 2026; A549 cells, 1 h infection) to try the pipeline without downloading a plate. They are the fields of the representative images.

Each file is a merged Z-stack in the format the pipeline reads: 16-bit, 1080 × 1080 px, 5 Z-planes and 2 channels (0: actin, CellMask; 1: nuclei, Hoechst).

| File | Group | Cells in the reference table |
|---|---|---|
| `C9_F13_Z_stack_merged.tiff` | BasR (basR G53V) | 18; cell 21 is the cell shown in the figure |
| `D10_F02_Z_stack_merged.tiff` | BasR (basR G53V) | none: an illustration field, not among the 10 analysed fields of its well |
| `B5_F11_Z_stack_merged.tiff` | KpSen (ancestor) | 16 |
| `D11_F09_Z_stack_merged.tiff` | Control (uninfected) | 21 |

`reference_january_Exp10.csv` holds the per-cell results of these fields from the Exp10 result table (55 cells, one row per cell), so a new run can be compared with them.

## Analyse one field and draw the figure

```bash
jupyter lab notebooks/single_image_walkthrough.ipynb     # uses examples/C9_F13 by default
```

The notebook goes from the raw stack to the figure: segmentation, Sato filter, skeleton, radial zones and the ten-ring profile. For cell 21 of C9_F13 it gives inner, mid and outer Sato-weighted densities of 0.0015, 0.0028 and 0.0048, the values in the reference table. To open another example, set `IMAGE` in the first cell.

## Run the batch pipeline on all four fields

```bash
python replication/run_v3.py examples/ out_examples/ --rings
python replication/compare_to_reference.py out_examples/results/cytoskeleton_analysis_v3_*.csv \
    examples/reference_january_Exp10.csv -o compare_examples/
```

The first command writes the per-cell table, skeleton images and the ten-ring profile to `out_examples/`. The second pairs each new cell with its reference cell by area and perimeter and writes the number of cells per field, the agreement per measurement and the well medians to `compare_examples/`. D10_F02 has no reference cells, so it appears only in the new table.

One field takes 1 to 1.5 min on a 4 GB GPU, so the four fields take about 4 to 6 min; add `--cpu` to run without a GPU, much more slowly.
