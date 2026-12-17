#!/usr/bin/env bash
# phantomjs 2.1.1 bundles OpenSSL 1.x, which cannot parse OpenSSL 3.x config
# files (e.g. /etc/ssl/openssl.cnf on modern distros) and aborts with
# "Auto configuration failed". CopraRNA only rasterizes local HTML files with
# phantomjs (no TLS), so point it at an empty config instead.
export OPENSSL_CONF="$CONDA_PREFIX/../phantomjs_empty.cnf"
: > "$OPENSSL_CONF" 2>/dev/null || true