---
title: Synthetic research access
topic_id: synthetic_research_access
language: en
audience: clinicians, researchers and access reviewers
epistemic_status: SIMULATED
source_version: R0 synthetic runtime
status: candidate
---

# Synthetic research access

[Learning catalogue](/sim/) › Synthetic research access · [Italiano](../it/accesso_ricerca_sintetica.md)

## In 20 seconds

Try a what-if question on an invented scenario. For example, run the model with a 30-day window, then try 60 days and compare the two curves. You can browse the catalogue before signing in. An approved research account can run the model and download its own results. Enter only invented inputs. Use results for exploratory research and teaching.

## How to get access

1. [Request access](/access/request/) using your email and a short description of the research or learning task. Use invented examples when describing the work.
2. Verify your email and wait for review. The reviewer assigns a time-limited research permission. The role and affiliation you enter describe your request.
3. Use the activation email to set your password. Sign in, open a synthetic scenario, and change one hypothetical input at a time.
4. Open your saved run to read the graph and export the underlying table. The printable report shows the selected run and your preceding run for the same scenario, when available. Choose **Print or save PDF** for a copy. If activation or access expired, ask the reviewer to reissue the link or renew access.

```mermaid
flowchart TD
    accTitle: From request to private results
    accDescr: Verify your email, obtain approval, activate your account and run a synthetic scenario. You can open your own results while access is active.
    A[Verify email] --> B[Reviewer approves] --> C[Activate account] --> D[Run synthetic scenario] --> E[Open personal results]
```

*Each arrow is a prerequisite. Approval assigns permission and activation makes the account usable. Renewals have their own review.*

## How to read the results

The horizontal axis is simulated time in days. The result view and its table describe the model under the selected inputs. Each run produces a single trajectory. The result reports uncertainty as unestimated. The JSON export includes the model source, input and summary checksums, and each file’s checksum. Choose **Open simulation form** to return to the inputs after viewing the results. Vary one input within its range and compare your saved runs. If a run is busy or the hourly limit is reached, wait before submitting it again. If it exceeds the computation time limit, try a shorter model window.

## Scientific details

The platform uses the [E1 exploratory research contract](../governance/INTENDED_USE.md). Read the [equations, units and model assumptions](../guides/mathematical_models_en.md) and the [indicator guide](../guides/simulator_kpis.md). A difference between model outputs quantifies the difference for the selected assumptions. Patient benefit, predictive validity and causal effects require independent evidence.

## Implementation and evidence

`accounts.services.decide_request` assigns the synthetic research group after verified review. `ProductAccessMiddleware.synthetic_access` applies the current account state and permission across all simulator aliases. `SimulationAttempt.run_model` produces the time series, and `simulator.views_manage.export_attempt` serves owner-scoped results. Regression coverage lives in `accounts/tests/test_synthetic_research.py`.

The learning catalogue, registration form, reviewer console and access notices link to this guide. [Return to the catalogue](/sim/) or [open the signed-in learning guide](/sim/getting-started/).
