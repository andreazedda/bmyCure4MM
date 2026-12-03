#!/bin/sh
# Run against a healthy, disposable Docker engine. Cleanup is scoped to this Compose project.
set -eu
umask 077

root=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
cd "$root"
source_sha=${1:?Pass the full Git SHA of the candidate}
printf '%s\n' "$source_sha" | grep -Eq '^[0-9a-f]{40}$'
test "$(git rev-parse --verify "$source_sha^{commit}")" = "$source_sha"

scratch=$(mktemp -d "${BMY_R0_WORK_ROOT:-${TMPDIR:-/tmp}}/r0-container.XXXXXXXX")
suffix=$(basename "$scratch" | tr '[:upper:]' '[:lower:]' | tr -cd '[:alnum:]')
project="bmycure4mm-$suffix"
export BMY_R0_IMAGE="bmycure4mm:$suffix"
export BMY_R0_PORT=${BMY_R0_PORT:-8766}
export BMY_R0_PAUSE_RESEARCH=0
python=${BMY_R0_PYTHON:-python3}

compose() {
    if [ -n "${BMY_R0_COMPOSE_BIN:-}" ]; then
        "$BMY_R0_COMPOSE_BIN" --env-file /dev/null -p "$project" -f deploy/r0/compose.yaml "$@"
    else
        docker compose --env-file /dev/null -p "$project" -f deploy/r0/compose.yaml "$@"
    fi
}

started=false
cleanup() {
    status=$?
    trap - EXIT
    if [ "$started" = true ]; then
        if ! compose down --volumes; then
            echo "R0_CLEANUP=FAIL project=$project" >&2
            status=1
        fi
    fi
    rm -rf -- "$scratch"
    exit "$status"
}
trap cleanup EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

mkdir "$scratch/source"
git archive "$source_sha" > "$scratch/source.tar"
# Keep Git archive permissions. The private scratch umask also applies to ordinary tar extraction.
tar -xpf "$scratch/source.tar" -C "$scratch/source"
docker buildx build --load --platform linux/amd64 --provenance=false --metadata-file "$scratch/image.json" \
    --build-arg "BMY_SOURCE_SHA=$source_sha" -t "$BMY_R0_IMAGE" "$scratch/source"
docker image inspect "$BMY_R0_IMAGE" > "$scratch/inspect.json"
digests=$("$python" - "$scratch/image.json" "$scratch/inspect.json" <<'PY'
import json
import re
import sys
from pathlib import Path

metadata, inspection = (json.loads(Path(path).read_text()) for path in sys.argv[1:])
entry, = inspection
assert entry["Architecture"] == "amd64" and entry["Os"] == "linux"
recorded = {item.split("@", 1)[1] for item in entry["RepoDigests"]}
manifest = metadata.get("containerimage.digest") or metadata.get("containerimage.descriptor", {}).get("digest")
if not manifest:
    manifest, = recorded
assert not recorded or manifest in recorded
assert re.fullmatch(r"sha256:[a-f0-9]{64}", manifest)
print(manifest, metadata.get("containerimage.config.digest", "UNAVAILABLE"), entry["Id"])
PY
)
read -r manifest_digest config_digest image_id <<EOF
$digests
EOF
case "$image_id" in "$config_digest"|"$manifest_digest") ;; *) exit 1 ;; esac
docker run --rm --platform linux/amd64 --network=none --user 10001:10001 --read-only \
    --entrypoint python "$BMY_R0_IMAGE" -c '
from importlib.util import find_spec
from pathlib import Path
assert find_spec("mmportal.settings_r0") is not None
assert Path("/app/staticfiles/accounts/access.js").read_bytes()
'
echo "R0_CONTAINER_NONROOT_SOURCE=PASS"

BMY_R0_SECRET_KEY=$("$python" -c 'import secrets; print(secrets.token_urlsafe(48))')
BMY_R0_MAIL_KEY=$("$python" -c 'import base64, secrets; print(base64.urlsafe_b64encode(secrets.token_bytes(32)).decode())')
export BMY_R0_SECRET_KEY BMY_R0_MAIL_KEY
started=true
compose up -d --wait --wait-timeout 240
container=$(compose ps -q web)
running_id=$(docker inspect --format '{{.Image}}' "$container")
case "$running_id" in "$image_id"|"$config_digest"|"$manifest_digest") ;; *) exit 1 ;; esac
test "$(docker exec "$container" printenv BMY_SOURCE_SHA)" = "$source_sha"
docker exec "$container" python -c 'from pathlib import Path; assert not Path("/app/.git").exists(); assert not Path("/app/docs/execution").exists(); assert Path("/app/staticfiles/accounts/access.js").is_file()'
test "$(docker inspect --format '{{range .Mounts}}{{.Type}}:{{.Name}}:{{.Destination}}{{end}}' "$container")" = \
    "volume:${project}_synthetic-state:/var/lib/bmy-r0"
test "$(docker inspect --format '{{.HostConfig.NanoCpus}} {{.HostConfig.Memory}}' "$container")" = "1000000000 1073741824"
printf 'R0_RUNNING_IDENTITY=PASS source=%s manifest=%s config=%s running=%s\n' \
    "$source_sha" "$manifest_digest" "$config_digest" "$running_id"

docker exec -i -e BMY_R0_BROWSER_STATE=/tmp/r0-browser-state.json "$container" \
    python -u - < docs/execution/R0_RESOURCE_PROBE.py
docker cp "$container:/tmp/r0-browser-state.json" "$scratch/browser.json"
docker exec "$container" rm /tmp/r0-browser-state.json
"$python" - "$scratch/browser.json" "$BMY_R0_PORT" <<'PY'
import json
import sys
from pathlib import Path

from playwright.sync_api import sync_playwright

handoff = json.loads(Path(sys.argv[1]).read_text())
origin = f"http://127.0.0.1:{sys.argv[2]}"
with sync_playwright() as playwright, playwright.chromium.launch() as browser:
    page = browser.new_page()
    page.context.add_cookies([{"name": "sessionid", "value": handoff["session"], "url": origin}])
    response = page.goto(origin + handoff["report"], wait_until="domcontentloaded")
    assert response.status == 200 and "Synthetic simulation report" in page.locator("body").inner_text()
    assert page.pdf(format="A4").startswith(b"%PDF-")
print("R0_CONTAINER_BROWSER_PDF=PASS")
PY
rm "$scratch/browser.json"

origin="http://127.0.0.1:$BMY_R0_PORT"
for path in /patients/ /api/patients/ /research/ /media/ /api/design-report/; do
    status=$(curl --silent --show-error --output /dev/null --write-out '%{http_code}' \
        --max-time 10 "$origin$path?test=PRIVATE-FIXTURE-LOG-SENTINEL")
    test "$status" = 404
done
docker exec "$container" sh -ec '
    if grep -rq PRIVATE-FIXTURE-LOG-SENTINEL "$BMY_R0_STATE_ROOT/logs"; then exit 1; fi
    python -m django verify_r0_state --restore-check
'
docker logs "$container" > "$scratch/container.log" 2>&1
if grep -q PRIVATE-FIXTURE-LOG-SENTINEL "$scratch/container.log"; then exit 1; fi
echo "R0_CONTAINER_DENY_AND_LOGS=PASS"
docker exec "$container" sh -ec '
    BMY_TEST_ROOT=$(mktemp -d)
    export BMY_TEST_ROOT
    trap "rm -rf -- \"\$BMY_TEST_ROOT\"" EXIT
    python -m django test --settings=mmportal.settings_test \
        accounts.tests.test_synthetic_research --noinput
'
echo "R0_CONTAINER_TIMEOUT_AND_AUTHZ=PASS"
docker inspect --format 'R0_CONTAINER_HEALTH={{.State.Health.Status}} oom={{.State.OOMKilled}}' "$container"
docker stats --no-stream --format 'R0_CONTAINER_RESOURCES={{.MemUsage}} {{.CPUPerc}}' "$container"
docker exec "$container" sh -c 'if [ -r /sys/fs/cgroup/memory.peak ]; then
    printf "R0_CONTAINER_MEMORY_PEAK_BYTES="; cat /sys/fs/cgroup/memory.peak
fi'
echo "R0_CONTAINER_VERIFIED=PASS"
