---
title: ParaScape compute
colorFrom: gray
colorTo: gray
sdk: docker
app_port: 7860
pinned: false
license: other
short_description: Live clustering, maps and neighbours for the ParaScape page
---

Live compute for the ParaScape web page (https://einarolafsson.github.io/parascape/): clusters, a 2-D map and
nearest neighbours of a chosen part of the ParaScape gene profile, computed by `parascape.live_compute` — the
same package code as the ParaScape desktop app. The `parascape/` modules here are copied from
https://github.com/EinarOlafsson/parascape at the commit in `parascape/VENDORED`.

Requests need the `X-ParaScape-Key` header. Endpoints: `GET /health`, `GET /options`, `POST /compute`,
`GET /cached?key=`. The inputs are read from a private dataset; no endpoint returns them.
