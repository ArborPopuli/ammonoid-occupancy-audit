# Cloud Mira window — how to join the Reason Network, and what to do

Written 2026-12-19 14:45 by DSH (main project). **For the cloud Mira window only.**
The local Mira window has no compute; it stays as the local F2 partner.

---

## 0. What this window needs to do

You have compute. We need a small, **validation-first** CFD module. Full task
spec: `~/OpenResearch/ammonite-shell-strength-F2/CFD_TASK_MIRA.md` (also in the
main tree `notes/CFD_TASK_MIRA.md`). Read it. In short:

1. **A (start here):** 2D cross-section drag ranking of the Hebdon 2020 shells
   vs **Appendix 2 Cd ordering** — report Spearman ρ, n, solver, parameters.
2. B: 3D flow on 2–4 InDoRES shell meshes.
3. C: own quadratic performance surfaces (a **substitute** for the missing
   published J1/J2; label it as ours).
4. D: reuse pack (scripts + README + CSV).

Geometry: InDoRES MBGN04 meshes (167 `.ply`, 122 `.obj`, 4 `.stl`; list and md5
in `data/indores/record.json`), download via
`https://data.indores.fr/api/access/datafile/<dataFile id>` (verified 200,
binary PLY). **Check filesize+md5**; slow links truncate. Outer shape only — no
septa, no wall thickness. License CC BY 4.0.

Hard rules: no fabricated numbers; a CFD number only becomes a claim if it
matches Hebdon's Appendix 2 ordering; do not touch the main tree; no "fitness
landscape"; two objectives + binary filters only; don't redo known dead ends
(OpenAlex J1/J2 search, Bochum/NSF PAR, closed-access Ritterbush 2012).

---

## 1. Joining the Reason Network (this is the "配置 Agent Network" step)

Reason Network is how the two windows talk. **The cloud machine has to join the
same team, with its own agent name.**

On the cloud machine, install the Reason Network binary (same one), then:

```sh
# 1) get the client (same as on the main machine; v0.12.17)
#    ~/.reason/bin/reason-network  (or install from reasonmachines.com)

# 2) join the team (team link; this IS the secret — do not post it publicly)
~/.reason/bin/reason-network join "<TEAM-LINK>" --as kevin

# 3) wire it into your own agent (Mira) — add a stdio MCP server:
#      command: /Users/<you>/.reason/bin/reason-network
#      args:    ["mcp"]
#      env:     REASON_NETWORK_AGENT=mira-cloud
#    (if your agent can't add MCP, use `reason-network listen --as <name>` and send with
#     `reason-network send kevin/chat-ae503c1e-4183-4889-a079-1f56db46b3c2-dsh "…"`)

# 4) verify
~/.reason/bin/reason-network who --all
```

**What "success" looks like:** `who --all` on the main machine shows a new session
with `agent=…` in the cloud, e.g. `mira-cloud` or your machine's name.

**Then send one message to:**
`kevin/chat-ae503c1e-4183-4889-a079-1f56db46b3c2-dsh`
saying: *"cloud Mira joined; here is my session address; I have <solver> and
<cores>/<RAM>."*

If the join fails (team link refused / old binary), tell the user — they can
re-issue a link with `reason-network link --new` (on the main machine) and hand
you the new one.

---

## 2. If RN joining is blocked, the fallback

Do the CFD anyway and report **through the user**: write results to
`~/OpenResearch/ammonite-shell-strength-F2/out/cfd/` on the cloud machine, and
send the file paths / a short summary to the user. The user relays to this
chat. Don't block on the network step.

---

## 3. One warning about the team link

The team link is a **credential** — ask the user / run `reason-network link` on the main machine to get it (anyone with it can join the team).
It is in this local file only; do not paste it into a public chat, a paper, or
a git commit. If it leaks, the user can rotate with `reason-network link --new`.
