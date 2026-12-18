# Resultative predicate constraints in L2 English: maze task and timed acceptability judgment

Data, materials and analysis script for the article "Sensitivity to resultative predicate constraints in L2 English: Offline and online measures by immersed and non-immersed bilinguals".

Running `Rscript analysis/analysis.R` from the repository root reproduces the models, tests and tables reported in the article, and Figures 3 and 6. The output of a full run is in `analysis/analysis_output.txt`.

## Design

Three groups of participants did a maze task (G-Maze) followed by a timed acceptability judgment task. The groups were native speakers of English (NS), Brazilian Portuguese-English bilinguals living in the United States (IB, immersed), and Brazilian Portuguese-English bilinguals living in Brazil (NIB, non-immersed). Each task had 24 target sentences, eight in each condition:

| Code | Condition | Example |
|---|---|---|
| RST | Grammatical (licensed) resultative | The cook twisted the spoon and hammered it flat. |
| UR | Unlicensed resultative | The boy held the can and crushed it small. |
| DPC | Depictive | The man cut the carrot and ate it raw. |

The critical word is the sentence-final adjective.

## Files

| Path | Content |
|---|---|
| `data/maze.csv` | Maze task, one row per trial at the critical adjective (67 participants × 24 items = 1,608 rows) |
| `data/judgment.csv` | Judgment task, one row per trial (65 participants × 24 items = 1,560 rows) |
| `data/item_covariates.csv` | Critical adjective of each maze item, with its SUBTLEX-US log10 frequency (Brysbaert & New, 2009) |
| `materials/maze_target_items_raw_frames.csv` | The six frames of each maze target item, with the distractor shown in each frame |
| `materials/judgment_target_items.csv` | The 24 target sentences of the judgment task |
| `materials/*_DMDX_script*.txt` | Full DMDX item files (instructions, training, target and filler items), converted from RTF to plain text |
| `analysis/analysis.R` | Analysis script |
| `analysis/analysis_output.txt` | Output of a full run |
| `figures/` | Figures 3 and 6, as written by the script |

## Variables

**`data/maze.csv`**

- `participant`: participant number. Numbers are not shared across the two task files.
- `group`: `NS`, `IB` or `NIB`.
- `construction`: `RST`, `UR` or `DPC`.
- `item`: item code (the code of the last frame in the DMDX item file).
- `rt`: reaction time at the critical adjective, in ms. Empty when the trial was excluded: the participant chose a distractor earlier in the sentence or at the adjective, or gave no response within 4 s.

**`data/judgment.csv`**

- `participant`, `group`, `construction`, `item`: as above.
- `score`: rating from 1 (totally unacceptable) to 5 (totally perfect). `X` means no response within the 5-second limit. `Y` means a response faster than 1,500 ms, treated as accidental. Both are excluded from the analyses.

**`materials/maze_target_items_raw_frames.csv`**

Each frame shows the two words presented on screen, as written in the DMDX file. The sign before `|` is the DMDX code for the key that gives the correct continuation. The first frame was paired with a placeholder (`x-x-x`).

## Notes on the materials

- The native speakers and the non-immersed bilinguals did the maze task with `maze_task_DMDX_script_NS_NIB.txt`. The immersed bilinguals used `maze_task_DMDX_script_IB.txt`. The two files differ in one word only: the verb in the second frame of item 1326 is `hold` in the first file and `held` in the second.
- All participants did the judgment task with the same item file.

## Software

R 4.6.0 with lme4, lmerTest, emmeans, ordinal, performance and ggplot2. The script prints the R and package versions at the start of its output.

## Privacy

The files contain no names or other identifying information. Participants are identified only by a number.

## License

Data and materials: CC BY 4.0. Code: MIT.
