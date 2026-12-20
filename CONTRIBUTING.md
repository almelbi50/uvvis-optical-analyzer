# Contributing

Bug reports, questions and pull requests are welcome, in English or Arabic.

**Reporting a wrong result.** Open an issue with the file (or a crop of it), the options used, the value you got and
the value you expected. Only attach data you are allowed to share.

**Proposing a change**

1. Fork the repository and create a branch.
2. Make the change and add a test whose expected value is known independently: a synthetic case, another
   program, or a published value.
3. Run `pytest`. If `src/uvvis_optical/core.py` changed, run `python notebook/build_notebook.py` and commit both.
4. Add a line to `CHANGELOG.md` and open a pull request that says what changed and how it was checked.

Say so in the pull request if a change was written with generative AI.
Everyone taking part follows the [Code of Conduct](CODE_OF_CONDUCT.md).
