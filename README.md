# pheno-engine

Per-cycle, rule-free phenometry from an NDVI time series. Two hundred lines, and `numpy` is the only
dependency.

The engine decomposes a yearly greenness curve into cycles and reports one value per axis per cycle:
vigour, sowing date, harvest, duration, fallow, and dry-season activity, plus a fractional cycle
count. It does not classify, does not need labels, and does not read or write rasters.

```python
from pheno_engine import derive_feat

F = derive_feat(nd, floor=0.19, slope_min=0.10, leg_floor=0.48, leg_weight=1.0)
F["ncyc"]   # fractional cycle count
F["a1"]     # first-cycle vigour (peak amplitude above the local base)
F["sos1"]   # first-cycle start of season
F["fal12"]  # fallow between the first and second cycle
F["dry"]    # mean greenness over the dry window
```

`nd` is `(H, W, T)` of NDVI. Every returned field is `(H, W)`.

## The operating point is an argument, not a default

`floor` and `slope_min` decide which rises in a curve count as crops, and `leg_floor` and
`leg_weight` decide the same for a partial cycle at either end of the year. **These are choices, and
they are not free.** Two settings an expert annotator cannot tell apart relabel a sixth of the
cropland in the study that motivated this package, so state the operating point you used.

The historical defaults (`leg_floor=None` falls back to `floor`, `leg_weight=0.5`) are kept so that
existing callers do not change behaviour silently. They are not a recommendation.

## Why it is its own package

The same engine runs in three places: the annotation tool
([ts-annotator](https://github.com/osmarluiz/ts-annotator)), the interactive navigator
([cycle-navigator](https://github.com/osmarluiz/cycle-navigator)), and the analysis behind a paper
([crop-continuum-paper](https://github.com/osmarluiz/crop-continuum-paper)). Each depends on this
package rather than carrying a copy, so the reading a user moves in the tool and the reading behind a
published figure are the same code, checkable rather than asserted.

## History

The engine's history as a module starts at the commit that pulled it out of
`CycleInspectWindow._derive_feat`. Everything before that lives in the
[ts-annotator](https://github.com/osmarluiz/ts-annotator) history, where the prototype was written
inside the annotation window.

## Install

```
pip install "pheno-engine @ git+https://github.com/osmarluiz/pheno-engine.git@v0.1.0"
```

## Licence

MIT.
