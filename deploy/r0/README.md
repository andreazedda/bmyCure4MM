# Synthetic research candidate on loopback

This deployment exercises the R0 account and research workflow with invented scenarios. It uses a fresh SQLite database, media and mail on one Compose-managed volume, process-local cache and broker settings, and a dedicated Docker network. The browser endpoint binds to `127.0.0.1:8766`. The application serves chart assets through owner-scoped routes. The worker and SMTP relay are absent from this local topology. The mail outbox uses a local file backend so verification and activation links stay in the dedicated volume.

## Start from a reviewed commit

Run the following from the repository root with Docker and the Compose extension. The supported Linux image uses `amd64`, as specified by `uv.lock`. Use a fresh project name and credentials for each independent run. Keep the environment file outside the source checkout or let the current shell carry the variables. The candidate rejects clinical import, case processing and demo-patient commands before opening the input files.

```sh
r0_sha=$(git rev-parse HEAD)
r0_build=$(mktemp -d)
git archive "$r0_sha" | tar -xf - -C "$r0_build"
export BMY_R0_IMAGE="bmycure4mm:r0-$r0_sha"
docker build --platform linux/amd64 --build-arg "BMY_SOURCE_SHA=$r0_sha" -t "$BMY_R0_IMAGE" "$r0_build"
export BMY_R0_SECRET_KEY=$(uv run --frozen python -c 'from django.core.management.utils import get_random_secret_key; print(get_random_secret_key())')
export BMY_R0_MAIL_KEY=$(uv run --frozen python -c 'from cryptography.fernet import Fernet; print(Fernet.generate_key().decode())')
docker compose -f deploy/r0/compose.yaml up -d --wait --wait-timeout 180
docker compose -f deploy/r0/compose.yaml exec web python -m django verify_r0_state --restore-check
```

Open the [loopback catalogue](http://127.0.0.1:8766/sim/). New installations start with registration and activation paused. `bootstrap_platform_owner` creates the dedicated fixture owner. Run `deliver_account_notifications` after transitions that enqueue messages. Read the resulting fixture messages inside the container under `/var/lib/bmy-r0/mail` and open the links locally. Email fragments and file contents stay out of evidence. Use the existing owner console to enroll the authenticator, open the registration controls and approve a fixture request. Keep the Compose project and its volume for a restart test, or use `docker compose -f deploy/r0/compose.yaml down` to stop it. A rollback to another candidate image preserves the volume. Repeating the test with another Compose project starts with independent state.

## Evidence required before external access

Compare the verified source SHA to the immutable image digest and the running instance. Verify volume identity, ingress rules, credentials and SMTP isolation on the approved target. Run access, privacy, rollback and restore checks there using fresh synthetic state. Confirm backup scope and retention. The local runserver is intended for loopback testing. A target deployment needs its own production server, TLS ingress, mail transport, file storage and capacity verification. The existing k3s release scripts operate on existing storage and are separate from this candidate.

The bilingual research access guides are served by the application documentation viewer because they link to its local catalogue and registration routes. The static documentation build continues to publish the general model and governance references.

For an automated reproduction on a clean Docker engine, install Chromium with the locked Playwright group and run `uv run --frozen --group screenshots sh scripts/check_r0_container.sh <full-git-sha>`. The verifier creates a randomly named Compose project and disposes of that project's fixture volume. It checks the source, running image, HTTP denials, timeout, exports and restore. Set `BMY_R0_WORK_ROOT` to an available scratch volume and `BMY_R0_PORT` to an unused loopback port if needed.

The [target bundle](k8s/README.md) provides the offline Kubernetes, HTTPS, storage and recovery configuration for the authorized pilot.

## Pause research access

Set `BMY_R0_PAUSE_RESEARCH=1` when recreating the local web service to deny scenario runs and downloads while leaving the catalogue, documentation and reviewer console available. Close admissions and activations separately in the existing reviewer controls. Record the reviewed image, UTC time, aggregate HTTP status and affected capability in incident evidence. Use the existing suspension or revocation controls for an affected fixture account. Keep the synthetic volume and logs for review. After verification, recreate web with the pause set to `0` and rerun the owner/foreign-owner tests before resuming the pilot.
