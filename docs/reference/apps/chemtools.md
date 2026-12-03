# App `chemtools`

## Scopo

Strumenti di chem-informatics integrati:

- parametri farmaco (utility)
- visualizzazione binding (HTML)
- similarity search (es. ligandi)

## Modello principale

`chemtools/models.py`:

- `ChemJob`: log, progress, output file, preferenze API (JSON)

## Esecuzione asincrona

Molti tool vengono eseguiti come job (spesso via Celery): vedi `chemtools/tasks.py`.

## Lingua e stato dell’analisi / Language and job status

Scegli **IT** o **EN** nella barra della pagina. La preferenza si mantiene nello stesso browser durante la navigazione e il polling. I codici PDB, gli identificatori di ligando e i log tecnici conservano i valori originali. Se un’analisi non riesce, consulta **Mostra il log**. **Riprova** accoda un nuovo tentativo e conserva il log dei tentativi precedenti.

Choose **IT** or **EN** in the page toolbar. The same browser retains the preference during navigation and polling. PDB codes, ligand identifiers and technical logs retain their original values. For a failed analysis, open **View log**. **Retry** queues a new attempt and keeps the previous attempts in the log.

`ChemJob.status_label()` usa l’avanzamento del tentativo corrente e riconosce le righe `ERROR:` nei log storici. La prova Chromium `chemtools.tests.browser_journey` verifica titolo, contrasto e lingua nelle transizioni della pagina. Il visualizzatore legge le versioni delle dipendenze con `importlib.metadata`.

