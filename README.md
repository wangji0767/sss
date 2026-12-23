# Kclub

Exact maximum $k$-club solver research code and reproducible experiment package.

## Layout

- [`LGR-Club/`](LGR-Club/README.md) — solver source (`src/`), learned reduction-policy
  model (`models/`), training/evaluation scripts (`scripts/`), tests (`tests/`), and
  research notes/experiments (`research/`). Start with
  [`LGR-Club/README.md`](LGR-Club/README.md) and
  [`LGR-Club/HANDOFF.md`](LGR-Club/HANDOFF.md).
- `instance/` — small benchmark graph instances used by the examples and tests
  (`DIMACS/`, `small_instance/`, `dataset/`, `instance/`, `instance_1idx/`, and
  `HighEnergy_maxC_8638_24806.txt`).

The very large graph collections (`instance/139/`, `instance/NDR/`, and
`instance/facebook/`, roughly 15 GB total) and generated `LGR-Club/build/` artifacts
are excluded from Git via `.gitignore` because of GitHub's file-size and repository
limits. Obtain those datasets separately and place them at the same paths to run the
full-scale benchmarks.

## Quick start

```bash
cd LGR-Club
make no-power
./build/bin/mkcb-no-power ../instance/DIMACS/football.txt -k 3 -quiet
```
