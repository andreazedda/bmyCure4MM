"""Bilingual KPI tooltips for simulator interfaces."""

from __future__ import annotations

KPI: dict[str, dict[str, str]] = {
    "tumor_reduction": {
        "en": "Simulated tumor reduction is 1 − (final tumor cells / initial tumor cells). Negative values indicate simulated growth.",
        "it": "La riduzione tumorale simulata è 1 − (cellule tumorali finali / iniziali). Valori negativi indicano crescita simulata.",
    },
    "healthy_loss": {
        "en": "Simulated healthy-cell loss is the decrease in modeled healthy cells divided by their initial count.",
        "it": "La perdita simulata di cellule sane è la diminuzione delle cellule sane nel modello divisa per il conteggio iniziale.",
    },
    "auc": {
        "en": "Area under the curve (AUC) integrates modeled drug concentration over the selected time window.",
        "it": "L’area sotto la curva (AUC) integra la concentrazione del farmaco simulata durante la finestra scelta.",
    },
    "durability_index": {
        "en": "Durability is the fraction of simulated time with tumor burden below its initial value.",
        "it": "La durabilità è la frazione del tempo simulato con carico tumorale inferiore al valore iniziale.",
    },
    "time_to_recurrence": {
        "en": "After the simulated minimum, this is the first day when tumor burden again exceeds half its initial value, if reached.",
        "it": "Dopo il minimo simulato, è il primo giorno in cui il carico tumorale supera di nuovo metà del valore iniziale, se raggiunto.",
    },
}


def tip(key: str) -> dict[str, str]:
    """Return KPI copy for tooltips or fall back to empty strings."""
    return KPI.get(key, {"en": "", "it": ""})
