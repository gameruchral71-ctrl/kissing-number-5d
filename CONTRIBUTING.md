# Contributing

Corrections are the most useful thing you can send. If a statement, a certificate or a checker looks wrong, please [open an issue](https://github.com/gameruchral71-ctrl/kissing-number-5d/issues) and say which file and which line.

Also welcome:

- a second checker written from scratch, in any language;
- a check that runs faster, as long as it stays exact;
- clearer explanations.

## Before you open a pull request

```bash
pip install -r requirements.txt pytest
python3 -m pytest
python3 check.py
```

Both must pass. GitHub runs the same commands, plus the longer checks.

## Rules

- Files listed in `SOURCES.sha256` are copies from Zenodo. Please do not edit them. If one is wrong, open an issue, and we will publish a corrected record first.
- A checker must decide with integers, fractions or rigorous error bounds. Say so clearly if part of it uses plain floating point.
- A new checker needs at least one test in which a damaged certificate is rejected.
- Credit earlier work. If someone proved a statement first, say so next to it.
