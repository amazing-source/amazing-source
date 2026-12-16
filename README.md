<p align="center">
  <img src="https://capsule-render.vercel.app/api?type=waving&color=0:0f172a,50:1e3a8a,100:06b6d4&height=190&section=header&text=Dilan&fontSize=72&fontColor=ffffff&fontAlignY=38&desc=software%20engineering%20%C2%B7%20game%20dev%20%C2%B7%20data%20%C2%B7%20research&descSize=17&descAlignY=60&animation=fadeIn" width="100%" alt="Dilan">
</p>

<p align="center">
  <img src="https://readme-typing-svg.demolab.com?font=JetBrains+Mono&weight=500&size=18&duration=2800&pause=900&color=22D3EE&center=true&vCenter=true&width=640&lines=roblox+liveops+%26+engineering;3+medals+at+nuit+de+l'info+2026;research+on+conway's+99-graph;testhunch+%C2%B7+test+selection+on+pypi" alt="typing">
</p>

<p align="center">
  im a student, but i do alot of stuff on the side and ai lets me go way faster on it, i don't just blindly do it though i make sure i understand the mechanism behind everything i do, helped me improve alot, reason for my absurd amount of contributions is that i switch from device to device and it helps me keep track between sessions.
</p>

<p align="center">
  <a href="https://github.com/amazing-source">
    <img src="https://img.shields.io/badge/GitHub-amazing--source-181717?style=flat-square&logo=github&logoColor=white">
  </a>
  <img src="https://img.shields.io/badge/Discord-a5949284-5865F2?style=flat-square&logo=discord&logoColor=white">
  <a href="https://orcid.org/0009-0009-2947-7746">
    <img src="https://img.shields.io/badge/ORCID-0009--0009--2947--7746-A6CE39?style=flat-square&logo=orcid&logoColor=white">
  </a>
</p>

---
### stack

<div align="center">

<img src="https://skillicons.dev/icons?i=ts,js,html,css,react,nextjs" height="42">
<img src="https://skillicons.dev/icons?i=py,c,lua,php,nodejs,fastapi,flask" height="42">
<img src="https://skillicons.dev/icons?i=docker,aws,git,githubactions,blender" height="42">
<img src="https://skillicons.dev/icons?i=postgres,sqlite,supabase" height="42">
</div>

### research

started research with my testhunch project, it really fascinated me so now i'm on strongly regular graphs and conway's 99 graph problem. manuscripts are on zenodo with their latex sources, graph data and verification code, waiting on independent review. all in **[strongly-regular-graphs-research](https://github.com/amazing-source/strongly-regular-graphs-research)**

- **conway's 99-graph** : a conway 99-graph, if it exists, has no symmetry at all. the order 3 and order 7 cases are proven by hand and formalised in lean 4 / mathlib (the order 7 one was only known by computer before)
- **[eight strongly regular graphs with parameters (243,22,1,2)](https://doi.org/10.5281/zenodo.25077279)** (dec 2026) : seven of them new, and they're counterexamples to two conjectures of reimbayev
- **[graphs of maximal asymmetry and a guess of erdős and rényi](https://doi.org/10.5281/zenodo.25063406)** (dec 2026) : erdős and rényi guessed in 1963 that their asymmetry bound is never reached, it is, already on 18 vertices

### hackathons

**nuit de l'info 2026** : 3 medals, on the **toyota**, **capgemini** and **salvia développement** challenges. i led the team and built the website : [site](https://nuit-de-l-info-tau.vercel.app) · [repo](https://github.com/amazing-source/nuit-de-l-info) · [toyota challenge repo](https://github.com/amazing-source/andon)

### roblox liveops & engineering

**indigo** : 11 months as a contractor on a six-game roblox portfolio, led by become a brainrot (122M visits, 39k peak ccu), with banana monkey at 34k peak, verity at 20k, waterslide at 17k and seal at 12k. started in qa, then bug fixes, shipping updates and running the liveops analysis. spotted become a brainrot dying and brought it back up, then did the same for more of their games. built the data analytics pipeline behind it myself : it collects the creator dashboard metrics, validates them against ground-truth exports, flags unreliable readings, and compares each release against normal day to day variation.

**now** : running liveops for 2 games totalling 3k ccu, finding the bottlenecks in their data and planning the updates. ran the a/b tests and thumbnails for 10k ccu games (sharp, mad murderer x), beating their previous winners. i also mentor people on roblox game making as a whole, liveops and ads.

### my own games

i make roblox games solo, code, 3d models, animations, sound, ui, and then the analytics and ads behind them.

- **[steal a car and escape](https://www.roblox.com/games/117024598464288)** : my driving heist game, live. car physics for touch, keyboard and gamepad, guard chases, a car economy, 12 languages, and a voice-guided tutorial that took completion from 61% to 69% on its first day. strictly typed luau, 1,300+ unit tests and lint on every change, profiled and optimized with the microprofiler, and a release process that checks the live build matches the repo byte for byte
- **drive lab** : a realistic driving engine for roblox. tyre and suspension model, gearboxes, drift and stability control, first-person cockpits, every car tuned against its real published numbers (skidpad, braking, top speed). i prepared the cars in blender (a ferrari 458 challenge with working doors, wipers and gauges), animated the driver's hands and made the engine and road audio
- **roblox dev suite** : a full development suite for roblox i built for myself, reusable kit + tooling around studio, rojo, lune unit tests, ci gates, release and verification tools, studio automation, the game above is built on it

### software engineering

- **jewelry e-commerce store** : followed a client end to end, from the market research and pricing to the store itself. shopify with a custom theme (custom sections, pushed with the shopify cli), a 46 product catalogue, product photos, payments and shipping set up
- **[ak auto](https://ak-auto-ten.vercel.app)** : site for a used car dealership near paris, next.js, tailwind, supabase, on vercel, with an admin side to manage the cars and an end-to-end playwright suite
- **[testhunch](https://github.com/amazing-source/testhunch)** : learns from CI history which tests a change is most likely to break and runs those first. on pypi, works with 6 test runners (pytest, vitest, jest, go, maven, cargo-nextest). 0.6 got a full overhaul : on real bugs put back into apache commons math, it cuts the whole CI run by 42 to 65% and still catches every failure (16/16), with the first red test after 2 s instead of 32 s. on 10 open source projects it never saw while tuning, it catches 90% of broken builds in 58% of the test time (66% for the usual "recently failed first" order), and on LRTS (ISSTA 2024, 10 java projects) it beats that baseline on all 10. my fix to LRTS itself got merged
- **conway 99 on aws** : ran the computer-assisted part of the research to the end on aws spot machines (c7a.8xlarge), with a queue i built : every input checked by sha256, each machine re-runs a calibration job before computing, a result only counts once it's pushed to github, and the machines enforce a hard budget cap themselves with a dead man's switch. the finite route it ran covered 156 lattice envelopes
- **guardian bot** : custom security bot for a discord server, discord.js + supabase, permanent bans that re-ban if anyone unbans, admin lockdown, auto-nuke on @everyone spam
- **uni stuff** : a cyberbullying detector in C with mistral ai, and bot detection in the comment sections of media accounts on X

---

<p align="center">
  <img src="https://capsule-render.vercel.app/api?type=waving&color=0:06b6d4,50:1e3a8a,100:0f172a&height=110&section=footer" width="100%" alt="">
</p>
