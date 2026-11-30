# Run from the repository root inside the bootstrap shell in setup-nix-shell.md.
rix::rix(
  r_ver = "4.4.2",
  r_pkgs = c("kableExtra", "remotes", "reticulate", "roxygen2"),
  system_pkgs = "cacert",
  git_pkgs = NULL,
  ide = "none",
  project_path = ".",
  overwrite = TRUE,
  shell_hook = ". ./shell-hook.sh"
)
