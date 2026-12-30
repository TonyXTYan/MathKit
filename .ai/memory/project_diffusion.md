---
date: 2026-12-29
status: open
---

# When diffusion grows

Codex proposed this lab as a textbook example beside the companion Lean library. Tony hadn't asked for it. He had it
reviewed on 30 December 2026 and asked for a fix: the first version showed only two cosine waves and their gains, so nothing on the page
looked like heat.

The lab now steps a temperature profile that a visitor can choose or draw, beside the exact answer, above the gain of every wave.
`eulerDiffusion` and `exactDiffusion` are new for it. The [derivation and checks](../../docs/diffusion.md) accompany them.
