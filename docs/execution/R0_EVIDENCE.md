# Evidenze del candidato professionale sintetico

## P01 e perimetro effettivo

| Controllo | Stato | Osservazione |
|---|---|---|
| Identità del checkout | PASS | `git status --short --branch`, `git rev-parse HEAD`, `git diff --stat origin/master HEAD`, `git ls-remote origin refs/heads/master`. Nessuna differenza d’albero tra il checkout iniziale e il riferimento storico. Nessun `AGENTS.md` trovato nelle directory applicabili. |
| Dipendenze iniziali | PASS | Python 3.11.11, uv 0.12.3 e Django 5.2.17. `uv lock --check` risolve 131 pacchetti. `uv.lock` SHA‑256 `49a7bbb5a4ad3b73bba6e13f83a5c76e6fb31e32af565c0e4ee4f67559a527a0`. |
| Baseline applicativa | PASS | 476 test Django di accounts, mmportal, simulator, clinic, twin_engine, chemtools e docs_viewer su SQLite usa e getta. |
| Baseline iniziale dei test impostazioni | FAIL | 7 asserzioni eseguite con impostazioni di sviluppo e import già in cache. Il test nuovo avvia un interprete con `DJANGO_DEBUG=0` e directory temporanee per ogni configurazione. Il codice di validazione delle chiavi è invariato. |
| Contratto di ricerca E1 | PASS | Il riferimento canonico è `docs/governance/INTENDED_USE.md`. Lo stato macchina risiede in `governance/release_claims.json` e `mmportal/governance.py`. La traiettoria sintetica è etichettata `SIMULATED`. Verifica completa di testo, grafici ed esportazioni nel browser del candidato resta distinta. |
| Lettura del k3s esistente | PASS | `/readyz` ha restituito `ok`. `web` 1/1 e `celery` 2/2 usano `sha256:4386402613f7c19237bc5d2074f0c0e3f3bfc3bc9c2f72d59ade688c95c4862c`. L’etichetta OCI di tale digest identifica `4a62cf7f1b6f05724faec203f2f3b8847f88868b`. `web` monta i PVC NFS esistenti di database, media e statici. Lettura di deployment e metadati dei pod, senza accesso ai dati. |
| Identità e isolamento sul target R0 | BLOCKED | Occorrono namespace/ingress e storage R0 autorizzati. Gli asset, lo schema, l’immagine e il backup del candidato su tale target sono `UNKNOWN`. |

## Matrice delle superfici del candidato

| Famiglia e canale | Ingresso e risorsa | Policy R0 |
|---|---|---|
| Registrazione e revisione | `accounts.urls` e `accounts.services` | Email verificata, revisione autorizzata, attivazione, scadenza, stato e versione sessione. Il console owner continua a richiedere MFA. |
| Ricerca sintetica | Tutti gli alias `sim`, `simulator`, `learn` | Catalogo e knowledge base fruibili secondo le route consentite. La navigazione ai dettagli, l’esecuzione, l’iframe e gli export richiedono un profilo attivo con gruppo R0. Per i risultati serve essere il proprietario. |
| Clinica web/API | `clinic.urls`, `clinic.api`, prognosis e dashboard | Diniego prima dei lookup, anche per anonimo, legacy, membro e owner. Le risposte per un ID di fixture esistente e uno assente hanno stessa forma e status, salvo la variabilità CSRF indipendente dalla risorsa. |
| Contesto clinico nel simulatore | Parametri URL, POST, twin preview, algoritmo | URL clinici negati su tutti gli alias. Il form rifiuta gli identificatori di assessment e `SimulationAttempt.run_model` rifiuta il contesto clinico anche se invocato direttamente. |
| Ricerca privata e artefatti | `twin_engine.urls`, report, `/media/`, riferimenti salvati | Nessuna route del motore clinico è abilitata. Il resolver delle sole esportazioni sintetiche accetta il file atteso per l’esecuzione e verifica l’impronta delle nuove esecuzioni. |
| ChemTools, design, coorti e ottimizzazione | `/chemtools/`, `/chem/`, `/api/chem/`, `/api/design-report/`, alias simulatore | Il middleware del candidato esclude le famiglie di route. Broker, cache dei risultati e cache Django restano locali al processo. Un tentativo singolo produce una sola traiettoria. La compatibilità dei moduli preesistenti resta verificata con le impostazioni originali. |
| Help e documentazione | `docs_viewer`, API help e glossario | Accesso in lettura. Guide EN/IT, rimandi alla UI e ai modelli. Il registro di esecuzione è escluso da viewer, MkDocs e immagine. |

## Slice locale C39, C03–C07, C12/C24, C25–C28, C38/C49

Prima, la configurazione di sviluppo condivideva percorsi del checkout e il ramo middleware senza profilo conservava le funzioni legacy. Anche un riferimento a un file diverso sotto `MEDIA_ROOT` poteva attraversare il resolver del singolo risultato. Il candidato usa un volume dedicato, un profilo Django separato e una lista di route/metodi con diniego di default. L’approvazione attribuisce il gruppo nell’unica transazione esistente. Ruolo e affiliazione dichiarati restano testo. Revoca e scadenza bloccano riuso del link, sessione e riaccesso ai risultati. Il riferimento persistito per una nuova esportazione include impronta di origine, lock, input e output. Un riferimento esterno al percorso stabilito per la singola esecuzione viene rifiutato.

Verifiche discriminanti in `accounts/tests/test_synthetic_research.py`: gruppo assente prima dell’approvazione e capability inutilizzabile finché non si attiva l’account, simulazione positiva con due valori di input in browser, risorse estranee, alias, profilo legacy, assenza della pagina clinica, metodi, clausole di cache e risposta senza ID. Il test altera un file CSV sintetico e richiede rifiuto del download. Gli invarianti dell’immagine e il ripristino SQLite sono esercitati tramite `scripts/check_r0_runtime.sh`.

Il candidato iniziale `42d93889e5d3f34bbb19f05dd02e8a173e100202` ha completato 485 test Django in 47,003 secondi, `mkdocs build --strict`, controllo di migrazioni e restore SQLite in memoria. I file di log locali conservano dettagli. La baseline numerica `dependency-lock-baseline-v1` passava prima delle modifiche.

## Verifiche successive

| Prova | Stato | Osservazione |
|---|---|---|
| Account, Django e regressioni | PASS | Sul commit applicativo `b6602fd021a4a4e3cfa35526de873577fb0ff0bf`, `pytest -q --ignore tests/e2e` ha completato 523 test con quattro avvisi Optuna preesistenti. Il runner Django aveva verificato 489 test prima degli ultimi ritocchi di presentazione. |
| Integrità scientifica | PASS | `python -m scripts.check_numerical_baseline` restituisce `dependency-lock-baseline-v1` con zero differenze. Il limite di 30 s interrompe l’integrazione solo quando scatta. I test su timeout e quota verificano rifiuto dell’export senza risultati. |
| Browser e PDF | PASS | Tre journey Chromium complessive. Sul commit applicativo finale è stata ripetuta quella R0, che percorre due account, e-mail, approvazione, quattro calcoli, grafico Plotly, CSV, report con un riferimento proprio e generazione PDF. Verifica anche diniego cross-account, tastiera, reflow a 320/390/768/1280 px, IT/EN, diagramma Mermaid e `mjx-container`. [Guida a 320 px](visual/guide-320.png) e [rapporto desktop](visual/report-desktop.png). |
| Runner browser storico | FAIL | `tests/e2e/pytest.ini` non è analizzabile. Con `pytest -c pyproject.toml ...`, gli 11 test docs del runner storico si fermano negli adattatori Django/Playwright con `SynchronousOnlyOperation`. Lo stesso errore è riprodotto nella baseline `b22008b` sul primo test. La suite Chromium mantenuta in CI è verificata separatamente. |
| Contrasto campionato | PASS | Navbar 4,501:1, stato hover 5,839:1, commento di codice 5,194:1. Misure dei browser test, con coverage limitata ai campioni verificati. |
| Link nel viewer e atlas | PASS | Il primo riscontro visivo mostrava quattro avvisi per route Django esistenti. La validazione ora risolve le route applicative e verifica i documenti locali. La prova in browser richiede l’assenza del falso avviso. `check_developer_atlas` passa su 31 moduli e 94 simboli dopo l’aggiornamento della firma del solver. `mkdocs build --strict` passa per il sito statico. |
| Dati del processo e registro HTTP | PASS | `scripts/check_r0_runtime.sh` verifica in un nuovo root DB, media, log, posta e broker, bootstrap, outbox, migrazioni e restore. Il probe HTTP su Django nativo `b6602fd` ha restituito 200 negli orizzonti di 7/30/60/365 giorni in 0,470–1,819 s. Due richieste contemporanee hanno restituito 200 in 2,587 s e 503 in 0,190 s. Cinque run salvate, sette messaggi al file backend, fonte verificata nel report privato, 404 cross-account e sentinel sintetico assente dai log. I tempi sono misure di sviluppo, con due attori. |
| Prova container intermedia | PASS | Per `cfe64dadc7d7dc44d41063bcd379e6ed67de9973`, immagine locale `sha256:0d461cadbe60e8b3017f1d4bbf8767df9115bcb051fbc453e8925958a1da9b72`. Startup Compose su loopback, posta locale, cinque run e ripristino SQLite. I quattro orizzonti hanno risposto in 1,127–4,571 s. La prova concorrente ha restituito 200 in 10,573 s e 503 in 0,607 s. Picco osservato 625.377.280 byte, limite 1 GiB e quota 1 CPU. |
| Build del candidato locale | PASS | Build OCI `linux/amd64` dall’archivio Git di `b6602fd021a4a4e3cfa35526de873577fb0ff0bf` con `uv sync --frozen`. Digest indice locale `sha256:5c3b2419e40a74630e03a77605c453295f7763445adcdfd51d1888112bfd15d8`, digest manifesto amd64 `sha256:7e5707d443f1a94f7bf2e9f7acf569362ecd2d01ac27a2da905c5836a4846510`. |
| Avvio e rilettura OCI finale | FAIL / BLOCKED | Compose si è fermato mentre containerd estraeva lo snapshot, con `input/output error` su `metadata.db`. `docker image inspect` ha riprodotto il guasto su blob del candidato già esportati. Lo storage dati macOS aveva circa 244 MiB disponibili. La rimozione delle sole copie temporanee di build ha portato lo spazio a circa 1,4 GiB, senza ripristinare la leggibilità dei blob. Il daemon locale risponde e anche l’inventario delle immagini precedenti riporta errori di I/O. Occorre un motore Docker con storage sano per ricostruire e riavviare il candidato finale. |
| Dipendenze e segreti | PASS | `pip-audit --local --timeout 40 --ignore-vuln GHSA-6w46-j5rx-g56g` restituisce zero vulnerabilità note, con una esclusione preesistente per strumenti di test. Scansione Git `gitleaks --redact=100` senza leak rilevati. |
| Salute configurazione deploy locale | PASS | `django check --deploy --fail-level ERROR` su `mmportal.settings_ci_deploy` senza errori. Resta l’avviso `security.W019` per l’iframe Plotly same-origin. Verifiche TLS, proxy e cookie sul target sono distinte. |
| CI protetta del candidato | NOT_RUN | I controlli equivalenti sono disponibili ed eseguiti localmente. Il commit resta nel branch locale. |
| Accettazione umana e match target | BLOCKED | Mancano target autorizzato, verifica di isolamento e condizioni del pilot, approvazioni umane e verifica delle quote sul nodo. |

Il probe ripetibile è [R0_RESOURCE_PROBE.py](R0_RESOURCE_PROBE.py). Per la prova in un container di fixture, usare `docker exec -i <container-r0> python - < docs/execution/R0_RESOURCE_PROBE.py`. Il probe crea soltanto due identità `example.test`, recapita nella mailbox locale e ripristina i controlli di ammissione dopo la prova.

## Correzioni emerse dalle prove

- Il lock supporta Linux amd64 e macOS arm64. La build Linux arm64 si è fermata correttamente per incompatibilità. La build locale successiva usa `--platform linux/amd64` e il file Compose dichiara la stessa piattaforma. Dopo aver spostato `BMY_SOURCE_SHA` sotto l’installazione delle dipendenze, BuildKit può riusare i layer sottostanti tra revisioni.
- La prima rete Compose `internal` impediva di pubblicare la porta dal runtime Docker locale. La configurazione riprovata usa una rete dedicata e pubblica il servizio solo su `127.0.0.1`. Il profilo imposta broker in memoria e posta su file. L’egress del futuro target R0 va verificato con i suoi controlli di rete.
- Nel primo container con `DEBUG=0`, `accounts.services.public_base` rifiutava il bootstrap perché l’origine era HTTP. Il contratto attuale accetta HTTP solo su loopback per sviluppo o per la mailbox su file del profilo sintetico. La prova verifica diniego con backend SMTP e origine non loopback. Il target con posta verso partecipanti richiede TLS e verifica di trasporto.
- `settings.py` indirizzava due handler nella directory `logs` del checkout. Tutti gli handler su file ora usano `DJANGO_LOGS_ROOT`. `settings_r0.py` disattiva i logger Django che possono includere il target HTTP, conservando il log di attività con nome della route, status, durata e IP redatto. Il test invia un sentinel sintetico nella query e richiede che sia assente dal volume e dallo stdout.

## Compatibilità, rischi e rollback

- Il profilo sintetico è esplicito, con le impostazioni esistenti per l’istanza preesistente. Nessuna migrazione di schema introdotta. Un rollback locale ripristina l’immagine precedente mantenendo il volume sintetico. La sua riconversione a volume clinico è fuori perimetro.
- I gruppi R0 si creano per prima approvazione e non assegnano permessi Django o flag staff. Le vecchie identità mantengono il comportamento consueto nel profilo preesistente. Un profilo esistente senza gruppo vede le guide nel candidato, con esecuzione ed export bloccati.
- La quota locale usa la finestra oraria del prodotto e un solo processo di calcolo per volume. Restano da verificare i limiti di tempo, memoria, I/O e retenzione sul candidato e sul target. Un cambiamento delle traiettorie richiede una decisione scientifica e un confronto versionato prima della promozione.
- Nessun dato di pazienti reali, dump, token o credenziale compare negli artefatti di verifica. L’importer e le simulazioni R1 si verificano solo con fixture e autorizzazioni distinte.
