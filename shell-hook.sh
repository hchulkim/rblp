# Sourced by nix-shell from the repository root.
export CURL_CA_BUNDLE="$NIX_SSL_CERT_FILE"
export R_LIBS_USER="$PWD/.Rlib"
export R_LIBS_SITE="$PWD/.Rlib${R_LIBS_SITE:+:$R_LIBS_SITE}"
mkdir -p "$PWD/.Rlib"
