# stable-env.sh - sourced by build-wasm.sh, make-state.sh and test/run_all.sh.
#
# stable_node ARGS... - run node with an environment that does not depend on
# who builds. SWI-Prolog writes parts of it into what it compiles and saves:
# HOME, the language setting and a start in / each change the bytes of the
# saved state. Relative paths in ARGS still work, except from /.
#
# HOME is a folder that does not exist, so no personal SWI-Prolog
# configuration is found either. Emscripten's libc accepts any UTF-8 locale
# name, so the language does not have to be installed.
stable_node() (
  if [ "$PWD" = / ]; then cd "$(dirname "${BASH_SOURCE[0]}")" || exit 1; fi
  exec env -i PATH="$PATH" HOME=/nonexistent LANG=en_US.UTF-8 TZ=UTC node "$@"
)
