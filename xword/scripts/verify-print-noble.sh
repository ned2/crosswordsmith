#!/usr/bin/env bash
# Reproduce the xword print delivery gate in a clean Ubuntu 24.04 x86-64 rootfs.
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
REPO_DIR=$(cd "$SCRIPT_DIR/../.." && pwd)
SCRATCH_DIR="$REPO_DIR/scratch"
STATE_DIR="$SCRATCH_DIR/xword-print-noble"
ROOTFS_DIR="${XWORD_PRINT_ROOTFS:-$SCRATCH_DIR/xword-print-g1/ubuntu-24.04-rootfs}"
ARCHIVE="$STATE_DIR/ubuntu-24.04-minimal-cloudimg-amd64-root.tar.xz"
IMAGE_BASE=https://cloud-images.ubuntu.com/minimal/releases/noble/release
IMAGE=ubuntu-24.04-minimal-cloudimg-amd64-root.tar.xz
UV_BIN=$(command -v uv)

mkdir -p "$STATE_DIR"

container() {
  local network_mode=$1
  shift
  bwrap \
    --bind "$ROOTFS_DIR" / \
    --ro-bind "$REPO_DIR" /work \
    --bind "$SCRATCH_DIR" /work/scratch \
    --ro-bind "$UV_BIN" /usr/local/bin/uv \
    --ro-bind /etc/resolv.conf /etc/resolv.conf \
    --proc /proc --dev /dev --ro-bind /sys /sys \
    --unshare-user --uid 0 --gid 0 --unshare-pid --unshare-uts --unshare-ipc \
    "$network_mode" --die-with-parent \
    --setenv HOME /root \
    --setenv PATH /usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin \
    "$@"
}

if [[ ! -f "$ROOTFS_DIR/.g1-extracted" ]]; then
  if [[ ! -f "$ARCHIVE" ]]; then
    curl -L -sS "$IMAGE_BASE/$IMAGE" --output "$ARCHIVE"
  fi
  expected=$(
    curl -L -sS "$IMAGE_BASE/SHA256SUMS" |
      awk -v image="$IMAGE" 'substr($2, 2) == image {print $1}'
  )
  actual=$(sha256sum "$ARCHIVE" | awk '{print $1}')
  [[ -n "$expected" && "$actual" == "$expected" ]]
  mkdir -p "$ROOTFS_DIR"
  tar -xJf "$ARCHIVE" -C "$ROOTFS_DIR" --no-same-owner \
    --exclude='dev/*' --exclude='./dev/*'
  mkdir -p "$ROOTFS_DIR/work" "$ROOTFS_DIR/usr/local/bin"
  cp --remove-destination /etc/resolv.conf "$ROOTFS_DIR/etc/resolv.conf"
  touch "$ROOTFS_DIR/.g1-extracted"
fi

if [[ ! -f "$ROOTFS_DIR/.g1-packages" ]]; then
  container --share-net apt-get -o APT::Sandbox::User=root update
  container --share-net env DEBIAN_FRONTEND=noninteractive \
    apt-get -o APT::Sandbox::User=root install -y --no-install-recommends \
    ca-certificates python3 libpango-1.0-0 libpangoft2-1.0-0 \
    libharfbuzz0b libharfbuzz-subset0 fontconfig poppler-utils
  container --share-net apt-get clean
  touch "$ROOTFS_DIR/.g1-packages"
fi

deps=(
  --with weasyprint==69.0
  --with pypdf==6.16.1
  --with cyclopts==4.20.0
  --with rich==15.0.0
  --with pytest==9.1.1
  --with pillow==12.3.0
  --with pypuz==2026.3.7
)

# Populate uv's cache while networking is allowed. Rendering below is isolated.
container --share-net uv run --no-project "${deps[@]}" -- \
  python3 -c 'import cyclopts, PIL, pypdf, pypuz, pytest, rich, weasyprint'

for pass_number in 1 2; do
  container --unshare-net env PYTHONPATH=/work/xword/src \
    uv run --offline --no-project "${deps[@]}" -- \
    pytest -q -rs -p no:cacheprovider \
      /work/xword/tests/test_print.py /work/xword/tests/test_cli.py
done

container --unshare-net env PYTHONPATH=/work/xword/src \
  XWORD_PRINT_MEASUREMENT_ENV=ubuntu-24.04-bwrap-amd64 \
  uv run --offline --no-project "${deps[@]}" -- \
  python3 /work/xword/scripts/measure_print.py --out \
    /work/scratch/xword-print-noble/metrics.json

for pass_number in 1 2; do
  pdf="$STATE_DIR/fresh-$pass_number.pdf"
  signature="$STATE_DIR/fresh-$pass_number.json"
  container --unshare-net env PYTHONPATH=/work/xword/src \
    uv run --offline --no-project "${deps[@]}" -- \
    python3 -m xword.cli print --from ipuz \
      /work/xword/tests/fixtures/sample.ipuz.json --out \
      "/work/scratch/xword-print-noble/fresh-$pass_number.pdf"
  container --unshare-net uv run --offline --no-project "${deps[@]}" -- \
    python3 /work/xword/scripts/inspect_print_pdf.py \
      "/work/scratch/xword-print-noble/fresh-$pass_number.pdf" --out \
      "/work/scratch/xword-print-noble/fresh-$pass_number.json"
  test -s "$pdf"
  test -s "$signature"
done

cmp "$STATE_DIR/fresh-1.pdf" "$STATE_DIR/fresh-2.pdf"
cmp "$STATE_DIR/fresh-1.json" "$STATE_DIR/fresh-2.json"
cat "$ROOTFS_DIR/etc/os-release"
cat "$STATE_DIR/fresh-1.json"
cat "$STATE_DIR/metrics.json"
