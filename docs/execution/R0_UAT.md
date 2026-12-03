# Accettazione del percorso di ricerca sintetica

Stato `BLOCKED_EXTERNAL_GATE`. Il proprietario deve indicare chi può partecipare, autorizzare il candidato con posta e storage dedicati e concordare le soglie prima della prova. Utilizzare esclusivamente scenari inventati e account per il pilot autorizzati. Per le misure registrare solo identificatori opachi e osservazioni prive di dati personali o clinici.

## Preparazione del facilitatore

- Seleziona professionisti al primo accesso alla piattaforma. Assegna un codice ai partecipanti e prepara due scenari inventati, un indirizzo email dedicato al pilot e un account revisore separato. Per ogni sessione annota commit applicativo, digest avviato, lingua e tipo di dispositivo.
- Proponi ogni compito come obiettivo, senza indicare il nome del pulsante, la schermata o l'ordine dei passaggi. Leggi la consegna nella lingua scelta. Lascia che il partecipante cerchi l'aiuto in autonomia. Registra separatamente i suggerimenti del facilitatore e l'aiuto trovato nell'interfaccia.
- Alterna italiano e inglese tra le sessioni. Includi navigazione solo a tastiera, un viewport mobile e un caso con testo ingrandito. Parti da un browser senza sessione del pilot. Fornisci una fixture pronta se un impedimento ambientale blocca i compiti successivi e registra quel blocco.

## Compiti osservabili

| Compito | Consegna al partecipante | Prova da registrare |
|---|---|---|
| Richiedere e attivare | Richiedi l’account, verifica l’email, attendi la revisione e imposta la password. Accedi al catalogo. | Esito dell’attività, bisogno di assistenza e chiarezza della distinzione tra verifica e approvazione. |
| Aprire lo scenario | Apri uno scenario inventato e trova la spiegazione degli input. | Comprensione del termine «sintetico», orientamento nel catalogo e ritorno al punto di partenza. |
| Eseguire un what-if | Esegui lo scenario due volte variando solo la durata da 30 a 60 giorni. Recupera entrambi i risultati. | Esito, eventuali errori di recupero, leggibilità su mobile e risultato della prova con tastiera. |
| Interpretare | Spiega che cosa rappresentano il grafico e la tabella e quando si può parlare di un risultato clinico. | Interpretazione di input ipotetico, traiettoria simulata e significato di incertezza non stimata. |
| Scaricare e dare feedback | Scarica il tuo CSV, trova la fonte nel JSON e invia un suggerimento sintetico. | Disponibilità dei file dopo nuovo accesso e comprensione della provenienza. |

Per il pilot, il piano propone almeno tre professionisti, almeno 4 attività su 5 completate senza aiuto, almeno il 90% di risposte corrette sulle etichette scientifiche e nessun caso in cui un risultato simulato venga interpretato come dato clinico reale. Registrare lingua, dispositivo, browser, versione del candidato, successo, tempo, richieste d’aiuto e risposta sull’interpretazione. Provare italiano e inglese, mobile e desktop. Contare come errore critico ogni interpretazione che porterebbe a usare il risultato per una decisione clinica.

## Scheda da compilare durante la prova

| Codice | Lingua e configurazione | Compito | Esito | Tempo | Aiuto richiesto | Difetto o citazione anonimizzata |
|---|---|---|---|---|---|---|
| | | | Autonomo / con aiuto / interrotto / blocco ambiente | | | |

Per l'interpretazione, chiedi che cosa significa «simulato», se un cambiamento dimostra un effetto clinico e che cosa significa «incertezza non stimata». Segna ogni risposta come corretta, parziale o errata e conserva l'eventuale azione che il partecipante dice che intraprenderebbe. Il responsabile approva la scheda aggregata, il digest, le eccezioni risolte e l'esito finale.

I casi critici riaprono il relativo requisito tecnico. `R0_HUMAN_ACCEPTED` richiede il report dei partecipanti autorizzati. `R0_RELEASE_ACCEPTED` e `GO_R0` richiedono la decisione esplicita sullo stesso candidato, insieme alle prove tecniche e di deployment.
