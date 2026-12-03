# Draft PR verso master

**Titolo** `Prepare and verify the isolated R0 synthetic research pilot`

**Branch** `codex/professional-research-r0` → `master`

**Commit applicativo per la prova esatta** `b6602fd021a4a4e3cfa35526de873577fb0ff0bf`

## Descrizione

Completa il profilo R0 con revisione di account non-staff, permessi revocabili, simulazioni a traiettoria singola e proprietà di risultati, grafici, CSV e rapporti PDF. Il pilot usa dati inventati e blocca le superfici cliniche e le risorse legacy. L’interfaccia conserva guide IT/EN, help contestuale e definizioni scientifiche.

Aggiunge una verifica Compose ripetibile che costruisce il commit richiesto, confronta l’immagine avviata con i digest della build ed esercita il candidato su storage usa e getta. Il bundle Kubernetes per il pilot prepara un nuovo namespace, storage e segreti distinti, ingress TLS, policy di rete, quote e backup verificabili. Il diff contiene il registro dei gate e le prove locali.

## Test e rischi

- Il commit applicativo ha già superato 523 test locali. Riutilizzare l’evidenza per il codice invariato. Eseguire i controlli mirati del nuovo verificatore e dei manifest.
- La build Compose, gli esiti CI e i risultati sul target sono registrati separatamente. La protezione remota richiede il contesto `required` di GitHub Actions e il branch aggiornato. Vedi [evidenze R0](R0_EVIDENCE.md).
- Il test browser storico fallisce nella configurazione e nell’adattatore async anche sulla baseline. La CI protetta usa le journey Chromium mantenute di account e documentazione. L’esclusione dal contratto CI conserva la classificazione `FAIL` per il runner storico.
- Il pilot richiede CNI, TLS, relay, storage e backup autorizzati. Restano da verificare il deny di rete dal target, restore di database e media, budget e osservabilità sul nodo, rollback e UAT. Vedi [bundle e controlli operativi](../../deploy/r0/k8s/README.md).

## Pubblicazione e verifiche protette

Il proprietario ha autorizzato pubblicazione e rollout limitatamente al pilot sintetico. La [PR #98](https://github.com/andreazedda/bmyCure4MM/pull/98) è aperta in draft verso `master`. La [verifica protetta](https://github.com/andreazedda/bmyCure4MM/actions/runs/47129650511) ha restituito `required=success` per la revisione operativa `c1e0f1432fc0b9256090b8069ebb8c0be73896c3`. Il job della PR valida il merge ref. Dopo aggiornamenti al branch, usare il risultato relativo al nuovo head.

Il [dispatch del candidato applicativo](https://github.com/andreazedda/bmyCure4MM/actions/runs/47129689540) ha archiviato, costruito e avviato il commit `b6602fd021a4a4e3cfa35526de873577fb0ff0bf` con le modalità previste da `scripts/check_r0_container.sh`. Gli altri job verificano il ref del workflow. Il sorgente applicativo della revisione operativa coincide con il candidato. Il digest della build CI e quello pubblicato in GHCR hanno evidenze distinte. Il rilascio e il merge richiedono le approvazioni previste.
