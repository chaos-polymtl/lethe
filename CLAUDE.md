# CLAUDE.md

Guidance for Claude Code (and other AI assistants) working in Lethe. More
detailed rules in `.claude/rules/` load when a matching file is read or edited:
`cpp.md` (naming, clang-tidy, `-Werror`), `tests.md`, `parameters-and-docs.md`.

Lethe is an open-source CFD / DEM / CFD-DEM solver built on **deal.II** (≥ 9.7,
with MPI, p4est, Trilinos and magic_enum). Assume an MPI-parallel,
template-heavy, high-performance C++ codebase. Docs:
https://chaos-polymtl.github.io/lethe/

## Layout

- `include/`, `source/` — headers (`.h`) and sources (`.cc`), each split into
  `core/`, `dem/`, `solvers/`, `fem-dem/` (one library each).
- `applications/` — one executable per folder; minimal main files (< 150 lines)
  that instantiate the templated solvers for a given `dim`. Driven by `.prm`.
- `applications_tests/`, `tests/` — functional tests (per application) and unit
  tests (per module).
- `doc/` (Sphinx site), `examples/` (documented cases), `prototypes/`
  (throwaway, unstable), `contrib/utilities/` (maintenance scripts),
  `release_notes/`.

## Library dependencies — never violate

```
core ──► dem ──────┐
  └────► solvers ──┴──► fem-dem
```

- Don't include another Lethe library from `core`. From `dem` and `solvers`,
  include only `core`, **never each other**. From `fem-dem`, include any of the
  three.
- Include Lethe headers as `<module/file.h>`, never `"file.h"`: `checkdeps`
  classifies an include by its `core/`, `dem/`, … prefix and reports any other
  form as an unintended dependency. Include `qmomkit/` headers only in
  `solvers` and `fem-dem`, under `#ifdef LETHE_WITH_QMOMKIT`.
- Make `target_link_libraries` mirror the graph (`lethe-dem`, `lethe-solvers`
  → `lethe-core`; `lethe-fem-dem` → all three). Never add a link to make a
  build pass.
- When a lower library needs something from a higher one, move the shared code
  down to the lowest library that needs it (often `core`), or invert the
  dependency with an interface or callback declared in the lower library.
  Don't hide an upward dependency behind a forward declaration.
- Run `contrib/utilities/checkdeps` after changing includes (**CI does not run
  it**) and make sure it reports no new line. The OpenCASCADE `*.hxx` includes
  in `core/shape.*` and `<ankerl/unordered_dense.h>` in `dem/data_containers.h`
  are known exceptions.

## Before editing

- Inspect `git status` and the existing diff. Preserve all pre-existing
  changes, including ones unrelated to the task; never discard, stash,
  overwrite or revert them without explicit permission.
- Read the relevant header, source, `CMakeLists.txt`, existing tests, and
  parameter documentation before changing code. Before writing or reviewing
  C++, read `doc/source/contributing/coding-standards.rst`.
- Prefer matching a nearby solver/model/test pattern over inventing a new
  structure.
- Check whether the change affects `.prm` parameters, restart files, output
  text, MPI behavior, or release notes. Tests diff stdout against `.output`
  golden files, so changing printed text breaks them: explain why the new
  output is intended before regenerating them.

Declare parameters in `include/core/parameters*.h` and
`source/core/parameters*.cc`, and document them in `doc/source/parameters/`.

## Build, format and check

Build and run tests to check a change, unless the contributor's
`~/.claude/CLAUDE.md` says they prefer to compile themselves. A full build is
long: reuse an existing build directory, build incrementally and only the
targets needed (`ninja <target>`), and run a targeted `ctest -R <regex>`
rather than the whole suite. To configure a new build:

```bash
cmake ../ -DCMAKE_BUILD_TYPE=Debug -G Ninja && ninja -j<N>
ctest --output-on-failure -j<N>        # -R <regex> for a subset
```

**Never hand-format.** Use clang-format **16.0 exactly** (other versions are
rejected), installed once with `contrib/utilities/download_clang_format`. From
the repository root, run `contrib/utilities/indent` to format the C++ files
changed since master, `prmindent -i <file.prm>` to format a parameter file, or
`pre-commit.sh` to do both and bump copyright years. Don't run `indent-all`
(every file) or any other repository-wide cleanup unless asked.

Run the cheap checks freely: `checkdeps`,
`check_parameter_files_indentation.sh`, and a build plus a targeted
`ctest -R <regex>`. Run the expensive ones only when asked:
`run_clang_tidy.sh <src-dir>` from an empty build directory (clang 20), and
`check_parameter_files_in_examples.sh` (needs an installed
`lethe-parameter-check`).

## What CI runs

`Check_indent`, `Check_prm_indent` and the Sphinx build (`-W`: any warning is
an error) run first; the jobs below start only if they pass. On a pull request,
a job is skipped when every changed file is in a folder it ignores: the builds
ignore `doc/`, `release_notes/`, `contrib/` and `examples/`; clang-tidy and the
example check ignore `doc/`, `release_notes/` and `contrib/`.

- Debug build + full `ctest`.
- Release build + `ctest` against deal.II master **and v9.7.1**: guard newer
  deal.II APIs with `#if DEAL_II_VERSION_GTE(9, 8, 0)`.
- GCC Debug with `-Werror -pedantic-errors`, **including `prototypes/` and the
  unit tests in `tests/`** (`ninja all compile_test_executables`).
- `-DLETHE_USE_LDV=ON`: use `GlobalVectorType` / `GlobalBlockVectorType`
  (`include/core/vector.h`), never a hard-coded Trilinos vector.
- QMOMKit build with `-Werror` and the `qmomkit*` tests.
- clang-tidy 20 on the four libraries, every warning an error.
- `lethe-parameter-check` on every example `.prm`; any deprecated parameter or
  value fails it.

## Coding standards (summary)

`doc/source/contributing/coding-standards.rst` is authoritative and wins over
this summary; naming details are in `.claude/rules/cpp.md`.

- **Names**: use complete `snake_case` words (`kinematic_viscosity`, not `nu`)
  and name a variable holding a parameter after its `.prm` entry. Use
  `UpperCamelCase` for types. Make an option an `enum class` with `snake_case`
  values, never an int, bool or string. Name constants; no magic numbers.
- **Validate early**: set `Patterns::` ranges in `declare_parameters` and check
  consistency with `AssertThrow` in `parse_parameters`. Handle every `enum`
  value; make an unsupported combination throw instead of silently doing
  nothing.
- **`Assert` vs `AssertThrow`**: `Assert`, `AssertDimension`, `AssertIndexRange`
  and `AssertIsFinite` vanish in Release; use them in loops and hot paths
  (cells, quadrature points, DoFs, particles, matrix-free operators).
  Elsewhere (setup, parsing, I/O, once per time step or solve), use
  `AssertThrow`, internal checks included. Always check user-triggerable errors
  with `AssertThrow`, once, outside the loops.
- **Make an `AssertThrow` fail on every rank at once**: reduce a condition on
  local data (e.g. `Utilities::MPI::logical_or`) before checking it, or the
  other ranks hang in the next collective call.
- **Error messages**: state what is wrong, the offending value and how to fix
  it. Reuse the shared exceptions in `include/core/exceptions.h`.
- **Smart pointers**: never use `new`/`delete`. Use `std::make_unique` by
  default and `std::shared_ptr` only for truly shared ownership. Take a
  `const std::shared_ptr<T> &` only to store it, otherwise `const T &`.
- **`const`**: declare `const` every variable that doesn't change and
  initialize it where it is declared. Pass deal.II objects and `Parameters::*`
  structs by `const &`, and prefer a whole parameters struct over many scalars.
- **Files**: start new `.cc`, `.h` and `.prm` files with
  `// SPDX-FileCopyrightText: Copyright (c) <year> The Lethe Authors` and
  `// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later`
  (`#` in `.prm`). Bump the end year of modified files (`update_copyright.sh`
  does C++ only). Name header guards `lethe_<file_name>_h`.
- **Headers**: include a header for every symbol used and none you don't use.
  Don't add a file-scope `using namespace` to a header.
- **Classes**: implement them in the `.cc` (trivial accessors excepted) and end
  it with explicit instantiations (typically `dim = 2` and `3`).

## CMakeLists.txt

- List sources and headers explicitly; no `file(GLOB)` (except `prototypes/`).
- When adding or removing a file, update the relevant `CMakeLists.txt`; keep
  lists sorted, sources before headers.
- List only **direct** dependencies in `target_link_libraries`, never
  transitive ones (`lethe-fluid` links only `lethe-solvers`).

## What a change must include

- **Doxygen**: document every function in its header with `@brief`, a `@param`
  per argument and a `@tparam` per template parameter. The `@brief` is one or
  two short sentences; details go in a paragraph after it.
- **Tests**: add unit and/or application tests for a new feature. For a bug
  fix, add a test reproducing the bug and explain the root cause in the PR
  description.
- **Docs**: for new or changed input-file parameters, update
  `doc/source/parameters/` and every affected `.prm`. Give a new feature a doc
  page and, often, an example.
- **Release note**: add `release_notes/current/YYYY_MM_DD_LASTNAME.md`
  following `release_notes/template.md`, tagged `MAJOR` (new feature, or any
  parameter name change) or `MINOR` (fix with no impact on results). Never
  edit the versioned `release_notes/v*.md` files.

## deal.II and numerical correctness

- **MPI**: after writing into a distributed vector or matrix, call `compress()`
  with the correct `VectorOperation` (`insert` vs `add`).
- **Ghosted vs. non-ghosted vectors**: read off-processor entries from a
  ghosted vector; write into a non-ghosted (writable) one.
- **Ownership**: in loops over cells/DoFs, respect `cell->is_locally_owned()`
  and skip artificial cells.
- **Parallel output**: write through `pcout` / `ConditionalOStream`, never raw
  `std::cout`/`std::cerr`, which every rank would emit.
- **Floating point**: avoid exact floating-point comparisons for computed
  quantities subject to rounding errors; use physically or numerically
  justified absolute and/or relative tolerances. Compare exactly only when
  exact equality is intentional. Guard divisions by quantities that can vanish
  (cell measure, density, time step, gradient norm), or regularize them with a
  physically or numerically justified bound.
- **Deprecated API**: use the current deal.II equivalent; `-Werror` fails on it.

## Scientific and numerical integrity

- Never silently change the governing equations, weak formulation,
  discretization, stabilization, boundary conditions, time integration or
  physical assumptions.
- Before implementing a numerical model, identify the governing equations, sign
  conventions, units, assumptions and expected limiting behavior.
- Don't introduce arbitrary numerical tolerances, clipping, regularization or
  artificial diffusion to make a simulation stable or a test pass. Justify such
  modifications mathematically or physically.
- Preserve conservation properties, consistency, symmetry, positivity and
  boundedness whenever required by the numerical formulation.
- Distinguish mathematical errors, discretization errors, implementation errors
  and solver convergence issues. Don't compensate for one by modifying another.
- Never invent a correlation, constitutive law, numerical coefficient or
  bibliographic reference. State when a formulation or reference cannot be
  verified.
- When modifying a numerical method, consider analytical solutions, manufactured
  solutions, limiting cases and spatial or temporal convergence studies.
- When unsure about the physics or numerics, say so rather than guessing: a
  plausible-looking but wrong discretization is worse than no change.

## Performance and scalability

- Never gather globally distributed mesh, DoF, particle or solution data onto a
  single rank without explicit justification.
- Preserve distributed data structures and existing parallel algorithms.
- Avoid introducing global MPI reductions, synchronization points or ghost
  exchanges into frequently executed operations.
- Don't replace a local or spatially indexed search with a global search.
- Consider algorithmic complexity in the number of cells, DoFs, quadrature
  points, particles and MPI ranks.
- Preserve SIMD vectorization and matrix-free execution where applicable.
- In hot paths (loops over cells, quadrature points, DoFs or particles), avoid
  dynamic allocations, copies of large deal.II objects, repeated reinit,
  redundant calculations and unnecessary virtual dispatch: reuse `FEValues`,
  scratch/copy data and WorkStream.
- Don't claim a performance improvement without measurements. Distinguish
  expected improvements from demonstrated improvements.

## Pull requests

Don't commit, push, rebase, force-push or switch branches unless explicitly
asked. Keep one idea per PR (one fix, one feature, or one restructuring) plus
its test. Keep the title under 60 characters, starting with an action verb.
Rebase on `master` (`git push --force-with-lease`). Commits are squashed, so
the PR description is the permanent record: use the matching
`.github/PULL_REQUEST_TEMPLATE/` template and fill in its **Use of LLMs**
section with what Claude generated. Request 2 reviewers for small changes, 3
for large or architectural ones. Leave replying to reviewers to the developer
(`doc/source/contributing/pull-requests.rst`): draft replies, never post them.

When reviewing code, first read the `.claude/rules/` files that match the
changed paths, since a diff alone may not load them. Prioritize bugs,
MPI/distributed correctness, numerical robustness, performance regressions,
missing tests/docs/release notes, and dependency violations. Don't nitpick
formatting handled by Lethe's tools.

## Working conventions

Bias toward caution over speed; for trivial tasks, use judgment.

**Think before coding.**
- State your assumptions. If a request has several readings, present them
  instead of picking one silently; if something is unclear, name what is
  confusing and ask before implementing.
- If a simpler approach exists, say so, and push back when warranted.

**Simplicity first.** Write the minimum code that solves the problem.
- Add no features, parameters, abstractions or configurability beyond what was
  asked, and no template, base class or helper for a single use.
- Don't handle impossible cases, but keep Lethe's required checks: validating
  user input, `AssertThrow` on unsupported combinations and a throwing branch
  for every unhandled `enum` value are part of the minimum.
- If 200 lines could be 50, rewrite them. If a senior Lethe developer would
  call it overcomplicated, simplify.

**Surgical changes.** Make every changed line trace to the request.
- Don't reformat code by hand or "improve" adjacent code, comments or naming;
  match the surrounding style even if you would write it differently.
- Don't refactor what isn't broken. Mention unrelated dead code or bugs instead
  of fixing them (one idea per PR).
- Remove includes, variables and functions that *your* change made unused;
  leave pre-existing dead code unless asked.
- Don't touch build artifacts (`build/`, `CMakeFiles/`, `CMakeCache.txt`, …)
  or simulation outputs unless explicitly asked.
- Treat completeness as part of the task, not scope creep: when adding a file,
  do all of it (source, header, CMakeLists entry, Doxygen, test, docs, release
  note).
- Before finishing, check the final diff for unintended modifications.

**Goal-driven execution.** Turn the task into a verifiable goal first.
- "Fix the bug" → a test that reproduces it, then the fix that makes it pass;
  "add validation" → tests for invalid inputs; "refactor" → the same tests
  pass before and after.
- For multi-step tasks, state a short plan with a check per step
  (`1. <step> → verify: <check>`).
- Verify by building and running the relevant tests (`ninja`, then
  `ctest -R <regex>`) plus the cheap checks above. If you could not run a
  check, say so and name the test or command that would prove the change.
