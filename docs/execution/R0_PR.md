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

Stato `BLOCKED`, in attesa di autorizzazione esplicita a push e PR. Il branch locale include i commit applicativi e il registro. Con autorizzazione, pubblicare su un branch dedicato e creare una PR draft verso `master`. Annotare lo SHA della PR e il suo merge ref, quindi attendere tutti i job richiesti. La CI della PR valida il merge ref, che identifica un artefatto Git distinto dal commit applicativo.

Per la prova container del commit applicativo esatto, dispatchare il workflow **Dependency and Reproducibility Gates** sul branch pubblicato fornendo `r0_source_sha=b6602fd021a4a4e3cfa35526de873577fb0ff0bf`. Il job costruisce tale sorgente mentre gli altri job verificano il ref del workflow. Per eseguire il contratto CI originario esattamente sul commit applicativo, serve un ref remoto autorizzato che punti a quel commit e il dispatch dei workflow di verifica applicabili su quel ref. Conservare link dei run, commit testato e digest. Tenere separati i workflow che pubblicano artefatti o eseguono deployment. Il rilascio e il merge richiedono le approvazioni previste.
