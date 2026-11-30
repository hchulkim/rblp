# R development shell

From the repository root, run `nix-shell --pure` to enter the checked-in environment. Run every R command there. The shell creates `.Rlib/` for local builds and exposes the packages provided by Nix.

## Change dependencies

Edit `generate_env.R`. List CRAN packages in `r_pkgs`, native tools and libraries in `system_pkgs`, and pinned Git dependencies in `git_pkgs`. Also declare the port's runtime and test dependencies in `DESCRIPTION` so other R installers can resolve them. [rix installation guide](https://docs.ropensci.org/rix/articles/installing-r-packages.html)

Run the following from the repository root with Nix and a configured nixpkgs source. The first command supplies R and rix just for regeneration.

```sh
nix-shell -p R rPackages.rix --run 'Rscript --vanilla generate_env.R'
nix-build shell.nix
nix-shell --pure
```

Review and commit the generator, generated `default.nix` and project `.Rprofile` together. On entering the shell, use `.libPaths()` in R to inspect the writable project library and Nix library paths.

The project shell extends the generated R environment in `shell.nix` with
the pinned Python backend and selects it through `RETICULATE_PYTHON`.
Keep backend pins and their hashes there when regenerating `default.nix`.
