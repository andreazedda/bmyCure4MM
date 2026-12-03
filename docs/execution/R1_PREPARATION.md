# Preparazione tecnica R1 con fixture sintetiche

R1 rimane chiuso. L’ambiente R0 rifiuta le API cliniche, i report per paziente e i comandi clinici, inclusi import e backfill, prima di leggere il dataset indicato.

| Componente | Base disponibile nel repository | Verifica residua per R1 |
|---|---|---|
| Import e provenienza | `twin_engine.research_dataset_import` valida bundle, schema, identificatori e semantica. Il comando esistente espone dry-run e anteprima dei conflitti. | Verificare in ambiente R1 sintetico la policy d’import per attore e caso, la revisione della fonte, la gestione dei backup, dei retry e dell’invalidazione. |
| Ruolo e autenticazione | `AccessProfile`, OTP owner, revisione e revoca delle sessioni nell’app `accounts`. | Definire i ruoli richiesti, il tipo di approvazione, la MFA dei professionisti, la scadenza e le procedure di revoca dello scope clinico. |
| Accesso per caso | Le route cliniche, DRF e Twin esistono. L’isolamento R0 è stato rafforzato prima degli handler. | Integrare grant per azione e caso, selettori comuni, scope in job e artefatti, log e revoca. Verificare con almeno due casi e due attori sintetici, inclusi liste, aggregazioni e scritture. |
| Riproducibilità e ricerca E1 | Registry e manifest del Twin, schemi dati e report. | Verificare fonte e readiness, holdout, incertezza e assunzioni per le funzioni che verranno offerte. Applicare la stessa policy ai report e ai riferimenti persistiti. |

Prima di qualunque caso reale servono il perimetro approvato dal proprietario, la base giuridica applicabile, eventuale consenso, fonte verificata, retention e accordo sul trattamento, un amministratore autorizzato per i grant e revisione clinica separata. Il lavoro sintetico sopra non comporta concessioni nominali né attivazione delle route R1.

La suite locale `twin_engine.tests` ha esercitato dry-run senza mutazioni, import ripetuto, provenienza, rifiuto dei conflitti, modifica fisica dell’artefatto e alias di compatibilità con fixture sintetiche. R0 rifiuta i due nomi del comando e le chiamate ai servizi di caricamento e import. Le suite non provano il consenso, l’ammissibilità della fonte o i permessi di un caso reale.
