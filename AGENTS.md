# Working on an R port

Read README.md and setup-nix-shell.md before changing the package. Use the repository root for package metadata, source, documentation and tests. Run R exclusively through the project Nix shell.

- Inventory the requested upstream release under `legacy/`. Trace public calls to their implementations and tests. Preserve the reference snapshot for comparisons.
- Identify a representative upstream example and boundary cases before implementing each operation. Record the upstream revision, input, expected output and any seed or tolerance alongside the tests.
- Implement in `R/`. Check types, names, dimensions, recycling, indexing, missing values and error conditions against upstream where applicable. Document intentional R-specific differences in the public help.
- Keep runtime code and tests independent of the legacy tree. Use small distributable fixtures. Keep package declarations and Nix dependencies in sync.
- Regenerate documentation and exports, build the source archive, check it, install it into the project library and exercise the installed API using the README commands. Report tested coverage, observed differences and remaining gaps.
