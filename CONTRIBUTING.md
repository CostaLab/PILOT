# Contributing to PILOT

Thank you for helping! Bug reports, ideas and pull requests are welcome.

## Report a bug or ask for a feature

Open an [issue](https://github.com/CostaLab/PILOT/issues) and choose a template. For bugs, please add the code, the full error and your versions.

## Change the code

1. Fork the repository and create a branch, e.g. `fix/<function-name>`.
2. Install your copy with the test tools:
   ```bash
   pip install -e ".[mudata,test]"
   ```
3. Make a small change, with a clear message per commit.
4. Run the tests (they use small synthetic data and take a few minutes):
   ```bash
   pytest test
   ```
5. If users see the change (name, parameter, default, output), update
   - the docstring of the function (it builds the [API page](https://pilot.readthedocs.io/en/latest/api.html)),
   - the docs pages in `docs/source/` and the matching notebooks in `Tutorial/`.
6. Open a pull request to `main`. The tests run automatically on GitHub.

## Code style

- NumPy-style docstrings with the correct parameter types.
- Clear error messages instead of debug prints, no hard-coded paths.
- Accept both numpy arrays and pandas DataFrames where users may pass either.
- Keep changes backwards compatible; when a name changes, keep the old name working.
