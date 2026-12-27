# Kclub

Exact maximum $k$-club solver code and DIMACS benchmark instances.

## Layout

- [`LGR-Club/`](LGR-Club/README.md) — solver source (`src/`), learned
  reduction-policy model (`models/`), training/evaluation scripts (`scripts/`),
  `Makefile`, and `requirements-training.txt`. Start with
  [`LGR-Club/README.md`](LGR-Club/README.md).
- `instance/DIMACS/` — DIMACS benchmark graph instances.

## Quick start

```bash
cd LGR-Club
make no-power
./build/bin/mkcb-no-power ../instance/DIMACS/football.txt -k 3 -quiet
```
