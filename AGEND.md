# HT29 TReK Coding Agenda

For future analysis code in this repository:

- Keep notebooks short, focused, and easy to rerun.
- Prefer direct, readable AnnData, pandas, numpy, and plotting code.
- Add clear comments throughout code cells using `# comment` style.
- Avoid saving extra `.tsv`, `.txt`, or intermediate output files unless they are explicitly requested or genuinely needed.
- Reuse the same gene set when comparing expression and VIPER protein-activity matrices.
- Avoid broad error-catching loops, defensive boilerplate, and extra validation unless a real bug or ambiguity requires it.
- Favor adaptable constants near the top of the notebook over hidden assumptions later in the code.
