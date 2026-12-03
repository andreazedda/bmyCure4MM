---
title: Accesso alla ricerca sintetica
topic_id: synthetic_research_access
language: it
audience: medici, ricercatori e revisori delle richieste
epistemic_status: SIMULATED
source_version: runtime sintetico R0
status: candidate
---

# Accesso alla ricerca sintetica

[Catalogo didattico](/sim/) › Accesso alla ricerca sintetica · [English](../en/synthetic_research_access.md)

## In 20 secondi

Esplora una domanda del tipo «che cosa succede se» su uno scenario inventato. Per esempio, esegui il modello con una finestra di 30 giorni, poi prova 60 giorni e confronta le curve. Il catalogo è consultabile prima dell’accesso. Con un account di ricerca approvato puoi eseguire il modello e scaricare i tuoi risultati. Inserisci solo dati inventati. Usa i risultati per la ricerca esplorativa e la didattica.

## Come ottenere l’accesso

1. [Richiedi l’accesso](/access/request/) con la tua email e una breve descrizione del lavoro di ricerca o didattica. Nella descrizione usa esempi inventati.
2. Conferma l’email e attendi la revisione. Il revisore assegna un’autorizzazione di ricerca con scadenza. Ruolo e affiliazione descrivono la richiesta.
3. Imposta la password tramite l’email di attivazione. Accedi, apri uno scenario sintetico e modifica un valore ipotetico alla volta.
4. Apri la tua esecuzione salvata per leggere il grafico e scaricare i valori in tabella. Il rapporto stampabile mostra l’esecuzione selezionata e, quando disponibile, la tua precedente sullo stesso scenario. Scegli **Stampa o salva PDF** per ottenere una copia. Se è scaduto il link o l’accesso, chiedi al revisore un nuovo collegamento o il rinnovo.

```mermaid
flowchart TD
    accTitle: Dalla richiesta ai risultati personali
    accDescr: Verifica l’email, ottieni l’approvazione, attiva l’account ed esegui uno scenario sintetico. Puoi consultare i tuoi risultati finché l’accesso è attivo.
    A[Verifica email] --> B[Ottieni approvazione] --> C[Attiva account] --> D[Esegui scenario] --> E[Apri i tuoi risultati]
```

*Ogni freccia indica un prerequisito. L’approvazione assegna il permesso e l’attivazione rende operativo l’account. I rinnovi richiedono una revisione dedicata.*

## Come leggere i risultati

L’asse orizzontale rappresenta il tempo simulato in giorni. Il grafico e la tabella descrivono l’andamento del modello con gli input scelti. Ogni esecuzione produce una sola traiettoria. Il risultato indica che l’incertezza non è stata stimata. Il file JSON riporta il sorgente del modello e le impronte di input, riepilogo e file. Dopo aver consultato i risultati, scegli **Apri il modulo di simulazione** per tornare agli input. Varia un input entro il suo intervallo e confronta le esecuzioni salvate. Se una simulazione è già in corso o hai raggiunto il limite orario, attendi prima di riprovare. Se il calcolo supera il tempo disponibile, prova una finestra temporale più breve.

## Approfondimento scientifico

La piattaforma segue il [contratto di ricerca esplorativa E1](../governance/INTENDED_USE.md). Consulta [equazioni, unità e ipotesi dei modelli](../guides/mathematical_models.md) e la [guida agli indicatori](../guides/simulator_kpis.md). La differenza fra due risultati quantifica il cambiamento nel modello date le ipotesi scelte. Benefici per il paziente, validità predittiva ed effetti causali richiedono evidenza indipendente.

## Implementazione e prove

`accounts.services.decide_request` assegna il gruppo di ricerca sintetica dopo la revisione della richiesta verificata. `ProductAccessMiddleware.synthetic_access` applica stato attuale e permessi a tutti gli indirizzi del simulatore. `SimulationAttempt.run_model` produce la serie temporale. `simulator.views_manage.export_attempt` rende disponibili i risultati al proprietario. I test di regressione sono in `accounts/tests/test_synthetic_research.py`.

Il catalogo, il modulo di registrazione, la console del revisore e gli avvisi di accesso rimandano a questa guida. [Torna al catalogo](/sim/) oppure [apri la guida didattica dopo l’accesso](/sim/getting-started/).
