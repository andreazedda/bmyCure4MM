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
| `R0_CONTAINER_VERIFIED` | PASS | Candidato esatto avviato in un profilo Docker isolato. Manifest amd64 `sha256:97385612540c70ab132c4dc805bd2e8c365c6ebcb00f86af1f2d1809269c1a89`. |
| `R0_CI_VERIFIED` | PASS sulla revisione operativa `6363636` | [PR #98, `required`](https://github.com/andreazedda/bmyCure4MM/actions/runs/47128170008) e [dispatch del candidato esatto](https://github.com/andreazedda/bmyCure4MM/actions/runs/47128247571) riusciti con Ubuntu 24.04. Ripetere dopo la correzione della build non-root. |
| `R0_TARGET_VERIFIED` | FAIL primo rollout | Namespace `bmycure4mm-r0`, tunnel dedicato `Ready`, due nuovi PVC Longhorn `Bound`. L’immagine originaria è stata scaricata dal cluster con il digest previsto. L'init non-root non poteva importare `mmportal.settings_r0` a causa dei permessi estratti dall'archivio Git. La ricostruzione dallo stesso sorgente ha superato la prova non-root. |
| `R0_HUMAN_ACCEPTED` | BLOCKED | Protocollo UAT pronto. Servono partecipanti, pilot autorizzato e risultati umani. |
| `R0_RELEASE_ACCEPTED` | BLOCKED | Resta l’approvazione sul candidato dopo CI, target e UAT. |
| `R1_PREPARATION_STATUS` | PARTIAL | Importer e provenienza esercitati con fixture sintetiche. Restano grant per caso e gate clinici, organizzativi e autorizzativi. |

`R0_TECHNICAL_READY` e `GO_R0` restano aperti. Il 3 dicembre 2026 il proprietario ha autorizzato push, PR, pubblicazione dell’immagine e deployment del solo pilot sintetico. Proseguire con la verifica del tag `r0-b6602fd-nonroot` e la ripresa del rollout Kubernetes. Eseguire la registrazione sul port-forward privato prima di pubblicare DNS, quindi validare l’edge pubblico con richieste e attivazioni chiuse. La posta di collaudo usa il filesystem del namespace con indirizzi `example.test`.
