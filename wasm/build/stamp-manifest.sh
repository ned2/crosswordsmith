#!/usr/bin/env bash
# stamp-manifest.sh — artifact provenance for the wasm bundle (hardening plan
# Batch 2, docs/plans/wasm-supply-chain-batch2.md §1).
#
# For each build output in $CLIENT_DIR (swipl-web.{js,wasm,data},
# swipl-web.deferred.wasm, and crosswordsmith.prc, the app's saved state the
# worker boots from) this records a sha256, copies it to a content-hashed sibling <stem>.<sha256:12><ext>, and
# writes build-manifest.json tying the set
# together with the swipl-devel commit, the compiled submodule SHAs
# (pins.sh $WASM_SUBMODULES), and the toolchain pins. It then writes the
# deployable worker.js from the tracked source worker.src.js with the hashed
# names stamped into its ASSET_NAMES line, so the worker loads the hashed set
# without fetching anything first. A CDN deploy ships the hashed set +
# worker.js (+ this manifest, as provenance: nothing fetches it); a partial
# deploy can no longer pair a new js with a long-cached stale wasm. It also
# writes worker.<sha12>.js, a comment-stripped copy of worker.js under a
# content-hashed name (manifest "worker" record), which a consumer can serve
# immutable and pass as the facade's workerUrl option.
#
# swipl-web.deferred.wasm is what split-wasm.py moved out of swipl-web.wasm. Its
# hashed copy is named swipl-web.<sha256:12>.wasm too, so host rules for the
# engine files cover it; the manifest tells them apart ("deferred": true, which
# a prefetch should skip).
#
# Deterministic on purpose: NO timestamps; buildId is derived from the
# artifact hashes, so identical inputs stamp a byte-identical manifest.
# Provenance degrades explicitly: without a git tree at $SWIPL_SRC the swipl
# fields are null — visible, never fabricated.
#
# Standalone and build-free (~1s): called by build-wasm.sh step 5 and by
# wasm/test/run_all.sh after it re-stages/re-qcompiles.
#
# Usage:
#   wasm/build/stamp-manifest.sh                # stamp the in-repo wasm/client/
#   CLIENT_DIR=… SWIPL_SRC=… stamp-manifest.sh  # override locations
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"
: "${CLIENT_DIR:=$REPO_ROOT/wasm/client}"
: "${SWIPL_SRC:=$HOME/src/swipl-devel}"
: "${WORKER_SRC:=$REPO_ROOT/wasm/client/worker.src.js}"

# shellcheck disable=SC1091
source "$SCRIPT_DIR/pins.sh"

ARTIFACTS="swipl-web.js swipl-web.wasm swipl-web.data crosswordsmith.prc"
# A split .wasm imports its placeholders from the module "placeholder.deferred";
# only SWI's full image (run_all.sh without a profile build) is not split.
if grep -aq 'placeholder\.deferred' "$CLIENT_DIR/swipl-web.wasm" 2>/dev/null; then
  ARTIFACTS="$ARTIFACTS swipl-web.deferred.wasm"
elif [ -f "$CLIENT_DIR/swipl-web.deferred.wasm" ]; then
  echo "stamp-manifest: $CLIENT_DIR/swipl-web.deferred.wasm does not belong to the unsplit swipl-web.wasm next to it" >&2
  exit 1
fi

for a in $ARTIFACTS; do
  if [ ! -f "$CLIENT_DIR/$a" ]; then
    echo "stamp-manifest: missing $CLIENT_DIR/$a — build first (wasm/build/build-wasm.sh)" >&2
    exit 1
  fi
done

# profile provenance (payload plan Phases 2+3) — recorded ONLY when the
# caller states which profile produced the staged artifacts (build-wasm.sh
# step 2.6 and run_all.sh's profile-preferring staging both pass it). Null
# otherwise, matching the swipl-provenance policy: visible, never fabricated —
# this script cannot introspect a .data/.wasm to tell profile from full.
# packageList is the explicit -DSWIPL_PACKAGE_LIST configure input;
# staticExtensions is the ACTUAL foreign-plugin surface linked into the
# shipped swipl-web (everything else was dropped from the link); preload pins
# the .data keep-list. All from pins.sh — the single source of truth.
: "${PRELOAD_PROFILE:=}"
profile_json="null"
if [ -n "$PRELOAD_PROFILE" ]; then
  profile_file="$SCRIPT_DIR/preload-profile.txt"
  if [ ! -f "$profile_file" ]; then
    echo "stamp-manifest: PRELOAD_PROFILE=$PRELOAD_PROFILE but $profile_file is missing" >&2
    exit 1
  fi
  profile_sha="$(sha256sum "$profile_file" | cut -d' ' -f1)"
  profile_entries="$(grep -cvE '^\s*(#|$)' "$profile_file")"
  static_exts_json="$(printf '"%s", ' $WASM_STATIC_EXTENSIONS)"
  static_exts_json="[ ${static_exts_json%, } ]"
  profile_json="$(printf '{ "name": "%s", "packageList": "%s", "staticExtensions": %s, "preload": { "manifestSha256": "%s", "files": %s } }' \
    "$PRELOAD_PROFILE" "$WASM_PACKAGE_LIST" "$static_exts_json" "$profile_sha" "$profile_entries")"
fi

# swipl provenance — null (not guessed) when $SWIPL_SRC is not a git tree.
swipl_commit="null"
submodules_json="null"
if git -C "$SWIPL_SRC" rev-parse HEAD >/dev/null 2>&1; then
  swipl_commit="\"$(git -C "$SWIPL_SRC" rev-parse HEAD)\""
  # the WASM-compiled submodules (pins.sh $WASM_SUBMODULES — the same set
  # verify-pin.sh asserts on)
  # shellcheck disable=SC2086
  submodules_json="$(git -C "$SWIPL_SRC" submodule status $WASM_SUBMODULES 2>/dev/null \
    | awk '{ sha=$1; sub(/^[+\-U]/, "", sha); printf "%s\"%s\": \"%s\"", sep, $2, sha; sep=", " } END { if (NR==0) exit 1 }' \
    | sed 's/^/{ /; s/$/ }/')" || submodules_json="null"
fi

# licence notice: the deployable bundle must be self-contained — copy the
# notice in next to the artifacts so "deploy wasm/client/" ships it, and the
# manifest's "licenses" field can name a SIBLING file a consumer actually has
# (a repo-relative path is meaningless once the bundle leaves the repo).
cp "$REPO_ROOT/wasm/THIRD_PARTY_NOTICES.md" "$CLIENT_DIR/THIRD_PARTY_NOTICES.md"

# hash + content-named copies (clean stale hashed copies first — the glob
# matches 12 hex digits only, so never swipl-web.deferred.wasm)
H='[0-9a-f]'; H="$H$H$H$H$H$H$H$H$H$H$H$H"
# shellcheck disable=SC2086
rm -f "$CLIENT_DIR"/swipl-web.$H.js "$CLIENT_DIR"/swipl-web.$H.wasm \
      "$CLIENT_DIR"/swipl-web.$H.data "$CLIENT_DIR"/crosswordsmith.$H.qlf "$CLIENT_DIR"/crosswordsmith.$H.prc \
      "$CLIENT_DIR"/swipl-web.$H.wasm.symbols
entry_lines=()
hashcat=""
for a in $ARTIFACTS; do
  sha="$(sha256sum "$CLIENT_DIR/$a" | cut -d' ' -f1)"
  bytes="$(wc -c < "$CLIENT_DIR/$a" | tr -d ' ')"
  stem="${a%.*}"; ext="${a##*.}"
  mark=""
  if [ "$a" = swipl-web.deferred.wasm ]; then stem=swipl-web; mark=', "deferred": true'; fi
  hashed="$stem.${sha:0:12}.$ext"
  cp "$CLIENT_DIR/$a" "$CLIENT_DIR/$hashed"
  entry_lines+=("$(printf '    "%s": { "hashed": "%s", "sha256": "%s", "bytes": %s%s }' \
                   "$a" "$hashed" "$sha" "$bytes" "$mark")")
  hashcat="$hashcat$sha"
done
# each wasm's symbol map (split-wasm.py), when staged: named after the wasm it
# describes so the pairing survives copying. A profiling sidecar, not a
# deployable — it is deliberately NOT in the manifest or the buildId.
for a in swipl-web.wasm swipl-web.deferred.wasm; do
  if [ -f "$CLIENT_DIR/$a.symbols" ]; then
    wasm_sha="$(sha256sum "$CLIENT_DIR/$a" | cut -d' ' -f1)"
    cp "$CLIENT_DIR/$a.symbols" "$CLIENT_DIR/swipl-web.${wasm_sha:0:12}.wasm.symbols"
  fi
done
entries="$(printf '%s,\n' "${entry_lines[@]}")"
entries="${entries%,}"          # drop the trailing comma (keep valid JSON)
build_id="$(printf '%s' "$hashcat" | sha256sum | cut -d' ' -f1)"

cat > "$CLIENT_DIR/build-manifest.json" <<EOF
{
  "v": 1,
  "buildId": "$build_id",
  "profile": $profile_json,
  "swipl": { "commit": $swipl_commit, "submodules": $submodules_json },
  "toolchain": {
    "emsdk": "$EMSDK_VERSION",
    "zlib": "$ZLIB_VERSION",
    "zlibSha256": "$ZLIB_SHA256"
  },
  "licenses": "THIRD_PARTY_NOTICES.md",
  "artifacts": {
$entries
  }
}
EOF

# fail loudly on malformed JSON rather than shipping a manifest the worker
# would silently fall back from
python3 -c "import json,sys; json.load(open(sys.argv[1]))" "$CLIENT_DIR/build-manifest.json"
echo "stamped $CLIENT_DIR/build-manifest.json (buildId ${build_id:0:12}…)"

# the deployable worker.js: worker.src.js with the hashed names in place of
# its unstamped `const ASSET_NAMES = null;` line (which must occur exactly
# once; anything else fails loudly rather than shipping a worker that would
# ask for unhashed names a hashed-only deploy does not have). Deterministic:
# same source + same hashes -> byte-identical worker.js.
python3 - "$WORKER_SRC" "$CLIENT_DIR/build-manifest.json" "$CLIENT_DIR/worker.js" <<'PY'
import hashlib, json, os, re, sys
src, manifest_path, out = sys.argv[1:]
text = open(src, encoding="utf-8").read()
placeholder = "const ASSET_NAMES = null;\n"
if text.count(placeholder) != 1:
    sys.exit(f"stamp-manifest: {src} must contain exactly one line "
             f"'const ASSET_NAMES = null;' (found {text.count(placeholder)})")
manifest = json.load(open(manifest_path))
names = {name: a["hashed"] for name, a in manifest["artifacts"].items()}
stamped = ("const ASSET_NAMES = "
           + json.dumps(names, separators=(",", ":"), sort_keys=True) + ";\n")
header = (f"// GENERATED by wasm/build/stamp-manifest.sh from worker.src.js for "
          f"buildId {manifest['buildId'][:12]} - edit worker.src.js, not this file.\n")
worker = header + text.replace(placeholder, stamped)
with open(out, "w", encoding="utf-8") as f:
    f.write(worker)

# The hashed, comment-stripped worker: worker.<sha256:12>.js. worker.js is
# no-cache (it is the mutable entry point), so every engine start revalidates
# it - one round trip, warm or cold. A consumer that knows the hashed name
# (from this manifest's "worker" record, e.g. at its own build time) passes it
# as the facade's workerUrl option and serves it immutable instead. Same code
# as worker.js minus whole-line // comments and blank lines; that strip is
# only safe while no code line holds a template literal or a block comment,
# so either fails the stamp rather than risk cutting through one.
lines = worker.split("\n")
for n, line in enumerate(lines, 1):
    code = line.strip()
    if not code.startswith("//") and ("`" in code or "/*" in code):
        sys.exit(f"stamp-manifest: worker line {n} has a template literal or block "
                 f"comment; the comment strip for the hashed worker is not safe: {line!r}")
stripped = "\n".join([lines[0]] + [l for l in lines[1:]
                                   if l.strip() and not l.strip().startswith("//")]) + "\n"
data = stripped.encode("utf-8")
sha = hashlib.sha256(data).hexdigest()
client = os.path.dirname(out)
for f in os.listdir(client):                 # stale hashed workers (never worker.src.js)
    if re.fullmatch(r"worker\.[0-9a-f]{12}\.js", f):
        os.remove(os.path.join(client, f))
hashed = f"worker.{sha[:12]}.js"
with open(os.path.join(client, hashed), "wb") as f:
    f.write(data)
# record it in the manifest, outside "artifacts" and the buildId: the worker
# is derived from the engine set (it embeds the hashed names), not part of it
record = (',\n  "worker": { "hashed": "%s", "sha256": "%s", "bytes": %d }\n}\n'
          % (hashed, sha, len(data)))
mtext = open(manifest_path, encoding="utf-8").read()
if not mtext.endswith("\n}\n") or '"worker"' in mtext:
    sys.exit("stamp-manifest: unexpected build-manifest.json shape for the worker record")
mtext = mtext[:-3] + record
json.loads(mtext)
with open(manifest_path, "w", encoding="utf-8") as f:
    f.write(mtext)
print(f"stamped {client}/{hashed} (comment-stripped, {len(data)} B; manifest \"worker\")")
PY
echo "stamped $CLIENT_DIR/worker.js (hashed asset names, no manifest fetch)"
