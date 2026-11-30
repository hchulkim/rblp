let
  env = import ./default.nix;
  inherit (env) pkgs;
  pyhdfe = pkgs.python3Packages.buildPythonPackage {
    pname = "pyhdfe";
    version = "0.2.1";
    src = builtins.fetchTarball {
      url = "https://codeload.github.com/jeffgortmaker/pyhdfe/tar.gz/refs/tags/v0.2.1";
      sha256 = "sha256-ug071o9tMtEWIIdNSNrOWm07Mt6L173aeUIpWBnDiNQ=";
    };
    propagatedBuildInputs = with pkgs.python3Packages; [ numpy scipy ];
    doCheck = false;
  };
  backend = pkgs.python3Packages.buildPythonPackage {
    pname = "pyblp";
    version = "1.3.0";
    src = builtins.fetchTarball {
      name = "d935faeb6502eb66d2776c7d11d47bcfed172c0a";
      url = "https://codeload.github.com/jeffgortmaker/pyblp/tar.gz/d935faeb6502eb66d2776c7d11d47bcfed172c0a";
      sha256 = "05lgfa2zj3c65abnp932cjxa59wa1k70pb0dwvrd1zigkk36jms9";
    };
    propagatedBuildInputs = with pkgs.python3Packages; [ numpy scipy patsy pyhdfe sympy ];
    doCheck = false;
  };
  python = pkgs.python3.withPackages (_: [ backend ]);
in env.shell.overrideAttrs (old: {
  buildInputs = old.buildInputs ++ [ python ];
  FONTCONFIG_FILE = pkgs.makeFontsConf { fontDirectories = [ pkgs.dejavu_fonts ]; includes = []; };
  RETICULATE_PYTHON = "${python}/bin/python";
})
