# Ripresa del rilascio professionale

## Checkout

- Repository `andreazedda/bmyCure4MM`, branch locale `codex/professional-research-r0`.
- Baseline di partenza `b22008befbba8da276a31103786ef8a02acd8b6c`, worktree iniziale pulito. La baseline storica dell’handoff `4a62cf7f1b6f05724faec203f2f3b8847f88868b` e il checkout iniziale hanno lo stesso albero. Il controllo in rete ha restituito quel commit per `origin/master`.
- Candidato applicativo R0 `b6602fd021a4a4e3cfa35526de873577fb0ff0bf`, albero `cb80c88b0ac6d14765423c65cccb54a4380e491f`. I commit successivi preparano verifica e distribuzione conservando quel sorgente applicativo. Eseguire `git rev-parse HEAD` per lo SHA della revisione operativa.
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
| `R0_CONTAINER_VERIFIED` | PASS | Build non-root dal candidato esatto nel profilo Docker isolato. Manifest amd64 `sha256:55794c7d2514154fe63f54cd270906ff07fe06973f83157471bc8a11eecdde2b`. |
| `R0_CI_VERIFIED` | PASS sulla revisione operativa `c1e0f14` | [PR #98, `required`](https://github.com/andreazedda/bmyCure4MM/actions/runs/47129650511) e [dispatch del candidato esatto](https://github.com/andreazedda/bmyCure4MM/actions/runs/47129689540) riusciti con Ubuntu 24.04 e verifica non-root. |
| `R0_TARGET_VERIFIED` | PARTIAL | Rollout attivo nel namespace `bmycure4mm-r0` con due PVC Longhorn esclusivi. DNS pubblico risponde, HTTPS 200 con certificato valido e redirect HTTP 308. Superate le prove CNI di diniego. In corso il completamento browser, backup con media e rollback. |
| `R0_HUMAN_ACCEPTED` | BLOCKED | Protocollo UAT pronto. Servono partecipanti, pilot autorizzato e risultati umani. |
| `R0_RELEASE_ACCEPTED` | BLOCKED | Resta l’approvazione sul candidato dopo CI, target e UAT. |
| `R1_PREPARATION_STATUS` | PARTIAL | Importer e provenienza esercitati con fixture sintetiche. Restano grant per caso e gate clinici, organizzativi e autorizzativi. |

`R0_TECHNICAL_READY` e `GO_R0` restano aperti. Il proprietario ha autorizzato il solo pilot sintetico. Il tag GHCR `r0-b6602fd-nonroot` è stato verificato. Il pilot risponde su [bmycure4mm-r0.clusterlab.uk](https://bmycure4mm-r0.clusterlab.uk/healthz/) con richieste e attivazioni chiuse. La posta di collaudo rimane nel namespace e usa indirizzi `example.test`. Prossimo task completare il browser autenticato, il ripristino offline SQLite con grafici e CSV e il rollback R0. I log operativi sono nell’area protetta `target` del profilo isolato su NVMe.
