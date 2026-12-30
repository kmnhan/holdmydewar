# holdmydewar contributor guide

These instructions apply to the entire repository.

## Project conventions

- Keep the thermal models and solvers in Rust. Use Python for studies, examples and independent checks.
- Keep the command names, JSON fields, units, signs and exit codes consistent across interfaces.
- For a change to a physical model, start with a simple case that has an analytical solution.
- Compare the calculated values with an independent reference. Specify the tolerance and its units.
- Use synthetic examples or data from an identified public source. Keep private models, local paths and generated results out of the repository.

## Rust and continuous integration

- Follow the [Rust support policy](development/checks.md#rust-version-support). Keep the minimum version in `Cargo.toml` and the test matrix consistent.
- Commit `Cargo.lock` with dependency changes.
- Return an error for invalid inputs. Identify the part, input or calculation that caused the error.
- Use one implementation for each physical law. Test sign, units, limits and conservation of energy.
- For parallel studies, compare the results and errors with independent solves. Check the case order with one and four workers.
- Keep the [local checks](scripts/check.py) and [continuous integration checks](development/checks.md) consistent. Pin each external action to a full commit ID.

## Python and packaging

- Support Python 3.12 and later. Keep the base installation free of optional scientific packages.
- Manage Python dependencies and development tools with uv. Commit `uv.lock` with changes to dependencies.
- Use `README.md` as the PyPI description. Keep the first calculation runnable with the installed package alone.
- Run Ruff, ty and the Git hooks as described in [Development](docs/validation.md#set-up-the-development-environment).

## Documentation standard

Use [ASD-STE100, Issue 9](https://www.asd-ste100.org/assets/files/ASD-STE100_ISSUE9.pdf) for user instructions, reference text, example descriptions and help text.

- Use American English. Use each general word with an approved meaning and part of speech.
- Use technical terms that have the same meaning in several independent peer-reviewed papers. See the [terminology references](development/terminology.md).
- Introduce the physical question before the method. Explain each new term with a part, a heat flow or a calculation.
- Use one term for each concept. Distinguish input field names from physical quantities.
- Apply rules 1.5 and 1.12 to technical nouns and verbs. Use an approved general word when it has the same meaning.
- Keep names and identifiers exact. Use code formatting for commands, fields, file names and literal values.
- Use active voice and simple verb forms. Do not use contractions or semicolons.
- In a procedure, number the steps. Give one instruction per step. Put a condition before the action. Use the imperative form.
- Use a maximum of 20 words per procedural sentence and 25 per descriptive sentence.
- Give each paragraph one topic. Use a maximum of six sentences per paragraph.
- Use short noun groups. Define abbreviations at first use if the reader needs the definition.
- Use SI units. Put a space between a value and its unit. Give the direction of positive heat flow.
- Use *heat load* for power that enters a part and *heat flux* for power per unit area.
- For a temperature, identify the location or the type of mean.

## Content and layout

Write for an engineer who must select a calculation, prepare a model and make a decision from the results.

1. Give the purpose and the applicable model conditions.
2. Identify the input file and the quantities that the user can change.
3. Give a complete command for an installed package. Identify the directory for each example file.
4. Identify the result field, its unit and the expected value or range.
5. Explain how to compare the result with a reference. Give a corrective action for each failure that you describe.

Start a procedure title with the action. Use tables for settings, units and comparable results.
Keep procedures separate from theory and verification data.
Put a limit next to the step or result that it affects. Remove a qualification if it changes no user decision.

Keep development history, implementation choices and internal identifiers out of the user guides.
Put engineering notes in `development/`. Put instructions and verification results in `docs/`.
Do not use promotional claims, conversational asides or comparisons with earlier versions.
Keep source references and test conditions with the verification results.
Distinguish calculated values from published values and measurements.

## Review before delivery

Run the standard checks from the repository root. For build changes, test the minimum Rust version and the current stable release.

```sh
uv run --locked --only-dev python scripts/check.py
```

- For each new command, add a runnable input file and a result row to the [example library](examples/README.md).
- Run each changed example and command. Compare the values, units, signs and convergence status with the documentation.
- Examine the headings and links. Read each sentence in context for meaning, grammar and word choice.
- For a change to a numerical method, run the applicable checks in [Verification](docs/validation.md). Use `uv run --locked --only-dev python scripts/check.py --full` for all reference cases.
- For a performance claim, give the workload, build, hardware, thread count and timing method.
