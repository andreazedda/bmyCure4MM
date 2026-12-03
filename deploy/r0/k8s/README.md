# Dedicated synthetic R0 target

This bundle is for a new pilot namespace, `bmycure4mm-r0`. Render and validate it offline. Applying or changing a cluster requires explicit deployment authorization.

## Inputs and isolation

- Choose a pilot-only HTTPS hostname, a Traefik ingress class with a `websecure` entrypoint, and an ingress-controller namespace whose pods have `app.kubernetes.io/name=traefik`. Verify that only this ingress can reach the proxy and that HTTP never reaches the app. A redirect on port 80, if required, is an ingress-controller decision.
- Choose two approved CSI StorageClasses that support `ReadWriteOncePod`. Provision new claims on storage dedicated to synthetic data. Verify bound PV names, CSI volume handles, and backing storage against the clinical inventory. Use block-backed filesystem storage suited to SQLite locking. Verify any NFS alternative independently before using it. The renderer does not reference an existing PV, snapshot, or clinical claim.
- Provision `r0-app` in the pilot namespace with keys `django-secret-key`, `account-token-encryption-key`, `sender-email`, and `owner-email`. Use dedicated keys and pilot identities. Establish recovery and versioning through the existing secret manager. Provision `r0-smtp` with `host`, `username`, and `password`. Use the pilot-only relay and verify its STARTTLS certificate and single approved IPv4 egress destination on TCP 587. Only maintenance receives relay credentials.
- Provision TLS Secret `r0-ingress-tls` in the pilot namespace with a certificate for the pilot host. Verify TLS trust, hostname, external TLS routing, and deny-by-default connectivity from an unauthorized pod. The policies depend on CNI enforcement and the declared selector identities. Treat node-local and control-plane access as part of the target trust boundary.
- Provide immutable digest references for the tested application and non-root Nginx image. Bind the release to the application source SHA and verify the actual workload image ID before using the pilot.

Example with documentation-only values:

```sh
python3 deploy/r0/k8s/render.py \
  --source-sha b6602fd021a4a4e3cfa35526de873577fb0ff0bf \
  --app-image "registry.example.test/r0@${APP_DIGEST}" \
  --proxy-image "registry.example.test/nginx@${PROXY_DIGEST}" \
  --host pilot.example.test --storage-class synthetic-csi \
  --backup-storage-class synthetic-backup-csi --smtp-ipv4 192.0.2.42 > r0-rendered.yaml
kubeconform -strict -summary -kubernetes-version 1.32.0 r0-rendered.yaml
```

The rendered secrets are references. The example expects a full `sha256:…` for each digest. The bundle starts with research paused. `--enable-research` requires the approved candidate, tested isolation and the pilot activation decision. Use the existing owner console to enroll MFA and manage requests. Bootstrap owner only with the approved pilot identity, in the designated namespace.

## Runtime checks and rollback

Gunicorn binds to loopback in a one-replica pod. Nginx serves the image's collected static files and proxies application requests. It has no database, media, backup, or secret volume. TLS terminates at the ingress and the proxy supplies a fixed HTTPS indication to the loopback application. Use the existing owner-scoped report and CSV views for result access. Both direct media and legacy clinical entrypoints must return 404.

Check startup and readiness, TLS/HSTS, Secure session and CSRF cookies, the CSRF Origin, the page CSP and same-origin Plotly iframe, static asset identity, and 404 for blocked routes. From an approved pod, check that egress succeeds only for cluster DNS and the dedicated relay on port 587. Check that the isolated namespace cannot reach a clinical service or volume. Record only status and timing, without credentials, private URLs or logs containing fixture tokens.

Run two independent participant fixtures with the configured CPU and memory ceilings. Capture rejection under contention, deadline behaviour, median and tail latency, memory peak and OOM status. Report the nodes, quota, CNI and storage driver separately from desktop results. For alerts use pod readiness, restarts and OOM, rate of 429/503/504 responses, PVC utilization, last `R0_BACKUP=PASS`, backup freshness and aggregate delivery failures. Give alerts an approved operator and incident response route before opening admissions. The included bounds are a 30-second integration deadline, one solver slot per volume, 45-second proxy read timeout, and bounded pod resource limits. Pilot sizing and alert thresholds remain subject to measurements on the approved target.

On the authorized target, run `python3 deploy/r0/k8s/check_target.py --context CONTEXT --host HOST --source-sha SHA --app-digest APP_DIGEST --proxy-digest PROXY_DIGEST` using verified platform manifest digests. It reads deployment, pod, ingress and PV/PVC metadata and issues anonymous HTTPS requests. It provides a separate identity and deny check. Run the authenticated workload, CNI isolation, relay, backup, recovery and rollback checks before recording target acceptance.

Controller and network policy references are available in the [Traefik ingress documentation](https://doc.traefik.io/traefik/routing/providers/kubernetes-ingress/) and the [Kubernetes NetworkPolicy documentation](https://kubernetes.io/docs/concepts/services-networking/network-policies/).

On regression close admissions and pause research. Roll back to the last verified digest using its complete rendered manifest and observe rollout on the isolated PVCs. Check that the database schema is compatible with the previous image before rolling back. Use an offline restore to a fresh volume when schema compatibility is unavailable. The legacy `auto-redeploy-k3s.yml` workflow operates on the pre-existing deployment and is outside this pilot.

## Backup and recovery

The maintenance container takes a checked online SQLite snapshot every six hours and retains seven days of snapshots on the separate backup PVC. It publishes only a completed file and deletes only its own dated snapshots. Monitor free space and freshness. Verify backup policy and off-node protection with the storage owner. SQLite snapshots cover the database. Use an approved quiesced backup of the synthetic state PVC for media artifacts, and verify their availability and checksums before reopening historical reports. Mail is delivered by the pilot relay and is outside the database snapshot.

For recovery, stop writes and mount a fresh synthetic state PVC and the approved backup PVC in an isolated maintenance job. Run `python /r0-config/backup.py restore <snapshot-name>`. The utility rejects an occupied restore volume, paths outside the snapshot naming contract and clinical rows. Before serving, run `python -m django verify_r0_state --restore-check`, then `python -m django quarantine_restored_accounts --post-restore-quarantine`. The latter closes admissions, invalidates restored capabilities and requires operator-controlled account recovery. Test account revocation, reports and exports on the restored copy before changing the deployment’s PVC references. Retain the former PVC for a defined rollback window and dispose of state, artifacts and backups only under the approved retention policy.
