# Ripresa del rilascio professionale

## Checkout

- Repository `andreazedda/bmyCure4MM`, branch locale `codex/professional-research-r0`.
- Baseline di partenza `b22008befbba8da276a31103786ef8a02acd8b6c`, worktree iniziale pulito. La baseline storica dell’handoff `4a62cf7f1b6f05724faec203f2f3b8847f88868b` e il checkout iniziale hanno lo stesso albero. Il controllo in rete ha restituito quel commit per `origin/master`.
- Candidato applicativo iniziale R0 `b6602fd021a4a4e3cfa35526de873577fb0ff0bf`, albero `cb80c88b0ac6d14765423c65cccb54a4380e491f`. Eseguire `git rev-parse HEAD` per lo SHA della revisione operativa.
- La verifica online di `b6602fd` ha riprodotto il modulo what-if che rimaneva invisibile dopo un risultato salvato. Il candidato correttivo `674444b719b0d9a760687ee9ae346ad483879b3f` mantiene i campi visibili nel profilo sintetico e aggiorna guide IT/EN e regressione Chromium. Il pilot continua a usare il digest precedente durante build e CI del correttivo.
- Handoff v4.3 del 3 dicembre 2026 estratto fuori dal checkout. Le 133 impronte del pacchetto corrispondono. Il contratto applicativo, i test e il comportamento misurato prevalgono sugli esempi storici.

## Stato e prove

- [CHANGE_STATUS.csv](CHANGE_STATUS.csv) mantiene tutte le 65 schede, con assessment, stato ed esito distinti.
- [RELEASE_SCOPE_MATRIX.csv](RELEASE_SCOPE_MATRIX.csv) conserva il perimetro del piano. [FEATURE_GATE_REGISTER.csv](FEATURE_GATE_REGISTER.csv) registra le decisioni in verifica senza attestare esiti sul target.
- [Evidenza R0](R0_EVIDENCE.md) descrive i controlli locali, le discrepanze osservate, i passaggi di rollback e le verifiche rimaste.
- [Accettazione umana](R0_UAT.md) contiene i compiti da eseguire con professionisti autorizzati. La prova umana è `BLOCKED` fino a selezione, autorizzazione e disponibilità del candidato approvato. [Preparazione R1](R1_PREPARATION.md) registra il software presente e i prerequisiti rimanenti.

## Gate e ripresa

| Gate | Stato | Evidenza o prerequisito |
|---|---|---|
| `R0_LOCAL_VERIFIED` | PASS | 523 test già registrati sul candidato applicativo. Verifiche mirate di regressione, browser, proxy HTTPS e restore su storage sintetico in questa ripresa. |
| `R0_CONTAINER_VERIFIED` | PASS | Build e avvio non-root del correttivo esatto. Manifest amd64 `sha256:64f6bfd248f5fcc46b5e5493f683fe97f4e40ad764ea9a35f67968deebc24769`. |
| `R0_CI_VERIFIED` | PASS sul candidato `674444b` | [PR #98, `required`](https://github.com/andreazedda/bmyCure4MM/actions/runs/47134660283) e [dispatch del candidato esatto](https://github.com/andreazedda/bmyCure4MM/actions/runs/47134731669) riusciti. |
| `R0_TARGET_VERIFIED` | PASS | Rollout `3/3` con digest verificato, tunnel `1/1`, due PVC Longhorn esclusivi, DNS, HTTPS, due account, what-if, export, CNI, restore e rollback. |
| `R0_DEPLOY_VERIFIED` | PASS | [Pilot sintetico](https://bmycure4mm-r0.clusterlab.uk/) con richieste e attivazioni chiuse. L’istanza clinica ha mantenuto la stessa generazione e lo stesso digest. |
| `R0_HUMAN_ACCEPTED` | NOT_RUN | Protocollo UAT pronto. Restano partecipanti autorizzati e risultati umani. |
| `R0_RELEASE_ACCEPTED` | BLOCKED | Resta l’approvazione sul candidato dopo CI, target e UAT. |
| `R1_PREPARATION_STATUS` | PARTIAL | Importer e provenienza esercitati con fixture sintetiche. Restano grant per caso e gate clinici, organizzativi e autorizzativi. |

`GO_R0` resta aperto. Il tag GHCR `r0-674444b` corrisponde al digest in esecuzione. La posta di collaudo rimane nel namespace e usa indirizzi `example.test`. Le fixture hanno accesso revocato. I log operativi sono nell’area protetta `target` del profilo isolato su NVMe. Restano la consegna degli avvisi a un referente autorizzato (C63), UAT (C64) e l’accettazione del rilascio.

## Attività successive al rollout R0

- Il rilascio separato di Drug Discovery ha corretto il titolo illeggibile della card e la persistenza IT/EN. Il candidato `57ca202eb75d51cde4794ba032b09f9bd6eca70b` e il digest effettivo dell’istanza preesistente sono tracciati nella [verifica del rollout della PR #99](https://github.com/andreazedda/bmyCure4MM/pull/99#issuecomment-7383940676). Sono verificati backup e restore, DNS/HTTPS, web, worker, job notifiche e browser a 390 px. Il digest R0 è quello riportato nella matrice sopra.
- Il lavoro R1 su fixture è nel checkout separato `codex/r1-case-grants`. Grant e MFA, alias per studio, verifica tecnica delle fonti, review indipendente e audit per la lettura sono disponibili per il seguito. Il registro del branch R1 dettaglia le evidenze e le integrazioni ancora necessarie. L’attivazione R1 resta chiusa.
