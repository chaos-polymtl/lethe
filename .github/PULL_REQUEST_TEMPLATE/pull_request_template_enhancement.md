<!-- Please, fill in the description as completely as possible.-->

### Description

<!-- Explain the content of the enhancement.
       Which existing model, solver or feature does it improve?
       What are the motivations and what was the limitation of the previous implementation?
       How is it integrated to the current code? -->

### Impact

<!-- What is improved compared to the previous implementation?
       If a model is enhanced: how do the simulation results change, and in which cases?
         Give the reference (article, theory guide) of the new formulation, if any.
       If the performance is improved: give the timings (or memory usage) before and after,
         with the case, the number of cores and the build type (Release) used to measure them.
         Are the results unchanged? -->

### Testing

<!-- How has this been tested?
       What are the new test(s) and what feature(s)/parameter(s) does it test?
       Are there changes and/or impacts on current tests, why?
       How did you ensure that the enhancement works (verification, validation, comparison with the previous implementation)? -->

### Documentation

<!-- Does this enhancement modify or introduce new simulation parameters? If so, describe them.
       Do the default values change? -->

### Use of LLMs (Large Language Models)

<!-- LLM-assisted contributions are welcome, but they must be declared.
       If an LLM (e.g. GitHub Copilot, ChatGPT, Claude, Cursor) generated a substantial portion
       of this pull request (e.g. more than a small fraction of the source code, or algorithms
       that are crucial for the functionality), describe here which parts were generated and
       what the LLM was used for.
       Write "None" if no LLM was used.
       By submitting this pull request, you confirm that you have reviewed and verified all
       LLM-generated content, and that you understand and accept responsibility for the
       proposed changes. -->

### Miscellaneous (will be removed when merged)

<!-- Anything that you would like to add that does not fit into any of the categories above.
       Note that any critical information should be in the categories above.
       Examples:
         Future changes or features that will be added in subsequent pull requests
         Any comments or highlights for the reviewers -->

### Checklist (will be removed when merged)
See [this page](https://chaos-polymtl.github.io/lethe/documentation/contributing/pull-requests.html) for more information about the pull request process.

Code related list:
- [ ] I have followed the [coding standards](https://chaos-polymtl.github.io/lethe/documentation/contributing/coding-standards.html)
- [ ] All in-code documentation related to this PR is up to date (Doxygen format)
- [ ] Copyright headers are present and up to date
- [ ] Lethe documentation is up to date
- [ ] Enhancement is covered by unit test(s) (preferred) or application test(s), and restart files are in the generator folder
- [ ] If parameters are modified, the tests and the documentation of examples are up to date
- [ ] If the performance is improved, the timings before and after are given in the description
- [ ] The branch is rebased onto master
- [ ] An entry describing the enhancement and its impact has been added in `/release_notes/current/` following the instructions of `/release_notes/template.md`
- [ ] Code is indented with indent-all and .prm files (examples and tests) with prm-indent

Pull request related list:
- [ ] Labels are applied
- [ ] There are at least 2 reviewers (or 1 if small feature)
- [ ] If any future work is planned, an issue is opened
- [ ] The PR description is clean and is ready to be used as the commit message when merging the PR
