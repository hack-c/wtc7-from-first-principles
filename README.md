# Could fire have brought down WTC 7?

A computer model of World Trade Center 7 that anyone can run. We gave it the building, the fires that were photographed on September 11, 2001, and the laws of physics. We didn't tell it how the building fell.

**[Read the page](https://hack-c.github.io/wtc7-from-first-principles/)**, or run `make view` to open it from your own copy.

## What happened when we ran it

- With our best guess for everything uncertain, the building stands. So it does in 64 random fires.
- Office fires bring it down only when the fire, the fireproofing and the structure are all far worse than our best guess, together.
- One dial runs from our best guess (0%) to our worst (100%). We ran ten near-identical fires at each step near the edge. The only change was the building's weight, by 0.1% or less.

| Dial | Fell |
|---|---|
| 40 to 60% | 0 of 6 |
| 65% | 2 of 10 |
| 70% | 2 of 10 |
| 75% | 7 of 10 |
| 80% | 8 of 10 |
| 85% | 9 of 10 |
| 90% and 100% | 2 of 2 |

- Those ten fires at each step all burn in the same pattern. Ten new patterns gave similar odds: 5 of 10 fell at 70%, and 8 of 10 at 75%.
- 16 of the 43 collapses start in the east, where the real one did. In all but one of those, the north face follows 5.6 to 8.5 seconds later. In the videos it took about 7.
- The same method applied to One Meridian Plaza, a Philadelphia tower that burned for about 19 hours in 1991 and stood, gives 0 collapses in 40 fires.

We also burned diesel in the machine room on Floor 5 for three hours from 3:30 pm, an idea from [a 2022 study](https://doi.org/10.1007/s10694-022-01225-2) by Orabi, Jiang, Usmani and Torero. The result depends on the fireproofing in that room:

| Fireproofing in the room | Rest of the day at our best guess | Dial at 60% |
|---|---|---|
| All in place | stands (1 of 1) | stands (4 of 4) |
| Missing from the truss diagonals | stands (1 of 1) | falls in 3 of 4 |
| Missing from everything | falls (4 of 4) | not run |

## Run it yourself

You need a C compiler, Python 3.10 or later, and about 2 GB of disk. It runs on Linux and macOS.

    pip install -r requirements.txt
    make                                  # builds the solver and both buildings, about a minute
    make check                            # 11 textbook answers and 7 real floor fires, about two minutes
    cd model
    python3 run.py middle                 # our best guess
    python3 run.py dial-70-0 dial-75-1    # two fires near the edge
    python3 results.py                    # your results next to ours

One WTC 7 fire takes one to three hours on one core. `run.py` uses every core (`CORES=4` limits it), and a stopped run picks up where it left off.

`python3 scenarios.py` lists every fire on the page:

| Name | What it is |
|---|---|
| `middle` | our best guess |
| `dial-40` … `dial-60`, `dial-90`, `dial-100` | one run at that dial setting |
| `dial-65-0` … `dial-85-9` | ten near-identical runs at 65, 70, 75, 80 and 85% |
| `random-00` … `random-63` | random fires |
| `only-fire`, `only-fireproofing`, `fire-and-fireproofing`, `only-structure` | one thing at its worst, the rest at our best guess |
| `cut-79`, `cut-79-80-81` | no fire, columns removed |
| `diesel-protected`, `diesel-bare`, `diesel-allbare` | a diesel fire on Floor 5, with fireproofing in that room in place, missing from the truss diagonals, or missing from everything. `diesel-allbare-1` to `-3` are repeats |
| `diesel-dial-60-protected`, `diesel-dial-60-bare` | the same with the dial at 60%. `-1` to `-3` are repeats |
| `diesel-only-protected`, `-bare`, `-allbare` | the diesel fire and no other |
| `diesel-truss-girder-bare` | fireproofing missing from the truss diagonals and the big girder beside them |
| `cut-truss-2` | no fire, the truss diagonals removed |
| `girder-lost-floor-13`, `girder-lost-six-floors` | the girder from the official account taken away |
| `newfire-70-0` … `newfire-75-9` | ten new fire patterns at 70 and 75% |
| `meridian-00` … `meridian-39` | One Meridian Plaza |

`make joint` runs the detailed study of that girder, about an hour.

## Will you get the same answers?

The inputs, yes: these scripts rebuild our building files byte for byte, and our fires too, apart from rounding in the last digit of `dial-90`.

A single run near the edge, not always. Between 65 and 85% a difference too small to measure decides whether the building stands, and a different processor or compiler rounds differently. Compare how many of the ten fall, not which ones. Away from the edge, single runs should agree. Our own results are in [`expected/results.csv`](expected/results.csv).

## What's here

| Folder | Contents |
|---|---|
| `model/` | the building, the fires and the solver (`solver.c`) |
| `joint/` | the girder at column 79, bolt by bolt |
| `page/` | the source of the page. `make page` rebuilds it; `pack_run.py` turns a recorded run into the 3D view |
| `docs/` | the finished page and its data |
| `expected/` | what each of our runs did |

`docs/story.json` holds the charts' numbers. It was put together from all our runs and is included ready-made.

## Where it is weakest

- **The inputs near the edge are guesses.** Nobody measured the joints, the concrete or how well the fireproofing insulated.
- **The odds are rough.** Two in ten could really be anything from one in 20 to half. New fire patterns were tried only at 70 and 75%.
- **The diesel fire is a what-if.** Its heat follows a standard fuel-fire curve, not a measurement, and the 3:30 pm start is our reading of when dark smoke was reported. NIST judged a serious fire there unlikely. We know of no evidence that the fireproofing in that room was missing.
- **It wasn't blind.** The model was corrected after an earlier version failed the One Meridian test, and against four of the seven floor fires.
- **It carries 25 to 27% artificial extra mass** to keep the arithmetic stable, which slows its falls a little.
- **Random fires 00 to 31** let girders leave their shelves slightly too soon (140 mm instead of 159). That makes collapse easier, and none fell.
- **No structural engineer has reviewed it.** A person and an AI built and checked it together.

It tests only fire and missing columns. Its limits aren't evidence for any other cause.

## Sources

- The building's geometry, member sizes and loads (`model/data/source_structure.json.gz`) are converted from the [open data](https://ine.uaf.edu/projects/wtc7) of the University of Alaska Fairbanks WTC 7 study, and corrected against NIST's documents. That study was paid for by Architects & Engineers for 9/11 Truth and concluded that fire did not cause the collapse. We use its measurements of the building, not its analysis. The download page states no licence that we could find.
- Fire positions and times: NIST NCSTAR 1-9, chapter 5.
- One Meridian Plaza: USFA TR-049; Garlock and Quiel, 2007.
- Floor fires: the Cardington tests (SCI and BRE reports); NIST Technical Note 2203 and related tests.
- Behaviour of hot steel and concrete: Eurocodes 2, 3 and 4, fire parts.

## Licence

Our code and page are under the [MIT licence](LICENSE). It doesn't cover the building data in `model/data/`, or anything made from it (`docs/geom.json`), which come from the University of Alaska Fairbanks study.
