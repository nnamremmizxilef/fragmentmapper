# Contributing to FragmentMapper

Thank you for your interest in contributing to **FragmentMapper**! Bug reports, validation datasets, documentation improvements, and pull requests are all welcome.

## Reporting Bugs & Requesting Features

Please use [GitHub Issues](https://github.com/nnamremmizxilef/fragmentmapper/issues) with the provided **Bug Report** or **Feature Request** template. For scoring or calibration bugs, include:

- Your FragmentMapper version (`Help → About FragmentMapper`) and operating system.
- The panel/size standard/analysis method used.
- A minimal anonymized `.fsa` / `.hid` trace or screenshot illustrating the issue whenever possible.

## Development Setup

```bash
git clone https://github.com/nnamremmizxilef/fragmentmapper.git
cd fragmentmapper
python3 -m venv .venv
source .venv/bin/activate   # Windows: .venv\Scripts\activate
pip install -r requirements.txt pytest pillow
```

Run the full automated test suite (headless Qt):

```bash
QT_QPA_PLATFORM=offscreen python -m pytest -v
```

To also run the external real-data ladder-matching tests locally, fetch the public reference `.fsa` traces once:

```bash
bash tests/get_test_data.sh
QT_QPA_PLATFORM=offscreen python -m pytest -v
```

## Licensing & Clean-Room Policy

FragmentMapper is released under the **MIT License**. Contributions must be your own original work or compatible with the MIT License:

- Do **not** copy or translate source code from GPL-licensed or proprietary fragment-analysis applications.
- Implementing publicly described scientific algorithms from peer-reviewed methods papers is welcome — please cite the original publication accurately in code docstrings, `README.md`, and `docs/manual/FragmentMapper_Manual.tex`.

## Pull Request Checklist

1. Add or update unit/GUI tests in `tests/test_core.py` or `tests/test_gui.py` covering your change.
2. Verify `QT_QPA_PLATFORM=offscreen python -m pytest -v` passes cleanly.
3. Update `README.md` and `docs/manual/FragmentMapper_Manual.tex` (and recompile `docs/FragmentMapper_Manual.pdf`) if user-facing behavior changes.
4. Keep raw `.fsa` / `.hid` file access strictly **read-only** and maintain **100% offline** default operation (no background network calls).
