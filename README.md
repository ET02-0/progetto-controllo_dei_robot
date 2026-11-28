BlueROV2 Heavy - Controllo adattivo di un ROV completamente attuato
Questo repository contiene il codice sorgente, i modelli di simulazione e la documentazione sviluppati per la Tavola 1 del modulo di Controllo dei Robot di Laurea Magistrale in Robotica e Automazione dell'Università di Pisa (A.A. 2025/2026).

Panoramica del Progetto: L'obiettivo del progetto è lo studio del controllo del BlueROV2 Heavy, un veicolo subacqueo a sei gradi di libertà con 8 propulsori, in presenza di incertezza parametrica. Il veicolo è modellato in coordinate di Eulero con la formulazione lagrangiana vista a lezione, e su di esso si confrontano la coppia calcolata e tre schemi adattivi (Craig, Li-Slotine, backstepping adattivo).
Il lavoro permette di:

1. Simulare il veicolo con massa aggiunta, attrito lineare e quadratico, peso e spinta, allocazione su 8 propulsori con saturazione, a partire da parametri di letteratura.
2. Confrontare i controllori su una missione di ispezione elicoidale di un pilone sommerso, con payload, attrito e massa aggiunta incerti.
3. Analizzare l'eccitazione dei parametri e la convergenza delle stime, e verificare la robustezza a rumore, corrente marina e payload fuori centro.

## Modello e regressore

La dinamica è M(q) q̈ + C(q,q̇) q̇ + D(q,q̇) q̇ + G(q) = τ, con C ricavata dai simboli di Christoffel (Ṁ − 2C antisimmetrica, verificato numericamente) e lineare in 22 parametri tramite un regressore Y(q, q̇, v, a). I parametri idrodinamici vengono da Ng e Krieg (2024); nel loro paper la riga di yaw della matrice di allocazione riporta 0.99, incompatibile con il resto dei dati, ed è stata corretta a 0.19. Le inerzie sono provvisorie (valori del BlueROV2 standard). Il modello riproduce i risultati analitici in anello aperto.

## Controllori e risultati

Sono implementati controllo cinematico (CLIK), coppia calcolata (CT), Craig, Li-Slotine e backstepping adattivo, con guadagno di adattamento γ·I oppure precondizionato sulla traiettoria di riferimento. Sulla traiettoria arricchita (T = 150 s, attrito +50% e massa aggiunta −20%), errore di posizione rms e errore di stima normalizzato:

Controllore
CT nominale
Craig
Li-Slotine
Backstepping
