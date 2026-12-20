"""A whole project, planned from the proteins it starts with and written as stages that stand apart.

The entry point a project owner reaches for. It asks for the proteins and nothing else it does
not mean to change: the position groups come off the record names, every dial off the method,
and the lab's standing stock off the directory the proteins sit in. What a run states instead is
exported beside what the method chose, so two plans that differ can say where
(`docs/adr/0032-the-project-resolves-each-stage-s-build.md`).

`plan_project` is the way in. `settings` resolves the run and hands each stage a build naming
only what that stage reads; `plan` plans fragment synthesis, hands its blocks on as a part
collection and plans the library's rounds from that collection alone; `overview` is the page
linking the stage directories; `cli` is the one verb.

This module coordinates and decides nothing. Fragment synthesis is `synbio.synthesis`'s, the
rounds and the final transfer are `synbio.igga`'s, and reading a well back is
`synbio.dmx`'s, so every stage plans the same way here as it does when it is run on its own.
"""

from synbio.project.overview import Stage, overview_of
from synbio.project.plan import Files, ProjectPlan, plan_project
from synbio.project.settings import ProjectSettings, read_settings, resolve

__all__ = [
    "Files",
    "ProjectPlan",
    "ProjectSettings",
    "Stage",
    "overview_of",
    "plan_project",
    "read_settings",
    "resolve",
]
