# Ripresa del rilascio professionale

## Checkout

- Repository `andreazedda/bmyCure4MM`, branch locale `codex/professional-research-r0`.
- Baseline di partenza `b22008befbba8da276a31103786ef8a02acd8b6c`, worktree iniziale pulito. La baseline storica dell’handoff `4a62cf7f1b6f05724faec203f2f3b8847f88868b` e il checkout iniziale hanno lo stesso albero. Il controllo in rete ha restituito quel commit per `origin/master`.
- Candidato R0 operativo `b6602fd021a4a4e3cfa35526de873577fb0ff0bf`. I commit successivi di sola evidenza aggiornano questo registro senza cambiare il candidato. Eseguire `git rev-parse HEAD` per lo SHA della revisione operativa.
- Handoff v4.3 del 3 dicembre 2026 estratto fuori dal checkout. Le 133 impronte del pacchetto corrispondono. Il contratto applicativo, i test e il comportamento misurato prevalgono sugli esempi storici.

## Stato e prove

- [CHANGE_STATUS.csv](CHANGE_STATUS.csv) mantiene tutte le 65 schede, con assessment, stato ed esito distinti.
- [RELEASE_SCOPE_MATRIX.csv](RELEASE_SCOPE_MATRIX.csv) conserva il perimetro del piano. [FEATURE_GATE_REGISTER.csv](FEATURE_GATE_REGISTER.csv) registra le decisioni in verifica senza attestare esiti sul target.
- [Evidenza R0](R0_EVIDENCE.md) descrive i controlli locali, le discrepanze osservate, i passaggi di rollback e le verifiche rimaste.
- [Accettazione umana](R0_UAT.md) contiene i compiti da eseguire con professionisti autorizzati. La prova umana è `BLOCKED` fino a selezione, autorizzazione e disponibilità del candidato approvato. [Preparazione R1](R1_PREPARATION.md) registra il software presente e i prerequisiti rimanenti.

## Gate e ripresa

- `R0_TECHNICAL_READY` aperto. Le prove locali degli account e della simulazione sono registrate. Restano il riavvio del candidato finale su uno storage Docker sano, i gate tecnici sul perimetro autorizzato, la CI protetta, la sicurezza dell’ingress HTTPS e la verifica di capacità, storage e ripristino sul target.
- `R0_DEPLOY_VERIFIED` bloccato per il candidato. Esistono riscontri in sola lettura per l’istanza preesistente. Occorrono un ambiente R0 dedicato autorizzato, digest, separazione dell’ingress, database, storage, backup e posta verificati sul posto.
- `R0_HUMAN_ACCEPTED`, `R0_RELEASE_ACCEPTED` e `GO_R0` bloccati fino ai controlli e alle approvazioni umane del candidato.
- `GO_R1` bloccato. Servono perimetro organizzativo, base giuridica, verifica della fonte, grant nominativi, MFA pertinente, decisione sulle superfici attive e accettazione separata. Il candidato R0 rifiuta l’import clinico anche in dry-run. Eseguire l’eventuale preparazione R1 su un ambiente sintetico distinto usando le fixture del repo.

Alla ripresa, ricostruire il commit applicativo `b6602fd` su un host Docker con storage disponibile e leggibile. Eseguire il probe HTTP Compose e la prova di restore con un volume sintetico nuovo prima di usare quel digest. Il test nativo sullo stesso sorgente e la prova container del candidato intermedio sono già registrati. Al primo accesso autorizzato al target R0, verificare digest, ingress, volumi, posta e restore su stato sintetico separato. Avviare CI e UAT solo sul candidato identificato. In caso di modifica locale, ripetere i controlli pertinenti e aggiornare SHA, expected e actual nel registro.
