# External CAD / engineering sources and training-data workflow

> **Status: proposed integration inventory.** Listing a source here does not mean ShipBrain has downloaded, licensed, integrated, tested, or trained on it. Audit each source before use. Tools and skills below are candidates, not current ShipBrain capabilities unless separately implemented and tested.

## Candidate sources

The SSH-style Git URLs supplied by the project owner are normalized to HTTPS links for browsing. `MYSTRAN` is already described elsewhere in the ShipBrain README; treat this entry as a revalidation/reuse request, not a second copy.

| Source | Candidate use to investigate | Initial status |
|---|---|---|
| [pzfreo/step2cam](https://github.com/pzfreo/step2cam) | STEP-to-CAM workflow knowledge; possible CAD/CAM tool adapter | Audit repository, license, dependencies, and supported operations |
| [Kai-Jungsthoefel/SOMA](https://github.com/Kai-Jungsthoefel/SOMA) | CAD / engineering workflow knowledge and possible tool integration | Identify scope and license before ingestion |
| [google-research/ple](https://github.com/google-research/ple) | Research/code reference; assess relevance to engineering and training | Identify project purpose, license, and data assets |
| [Show2Instruct/ifc-bonsai-mcp](https://github.com/Show2Instruct/ifc-bonsai-mcp) | IFC/Bonsai MCP integration candidate; possible BIM knowledge and tools | Audit license, MCP interface, and dependencies |
| [arXiv:2603.13098v1](https://arxiv.org/html/2603.13098v1) | SldprtNet multimodal CAD dataset/methodology reference | Paper-only source; verify dataset access and terms separately |
| [arXiv:2511.05533](https://arxiv.org/pdf/2511.05533) | Research reference | Inspect paper and any associated data/code; paper URL alone is not a dataset license |
| [hse95/nodal](https://github.com/hse95/nodal) | Candidate engineering/CAD code or knowledge source | Determine scope and license before ingestion |
| [PiotrSzulczewski/DNVGENIEtoFREECAD](https://github.com/PiotrSzulczewski/DNVGENIEtoFREECAD) | DNV Genie / FreeCAD interoperability and workflow knowledge | Audit license and any DNV proprietary content; do not ingest restricted rulebooks |
| [ghbalf/freecad-ai](https://github.com/ghbalf/freecad-ai) | FreeCAD AI workflow; possible CAD tool/skill | Audit license, supported FreeCAD versions, and execution model |
| [partcad/partcad](https://github.com/partcad/partcad) | Part/library and CAD project-management knowledge; possible adapter | Audit license, package/data sources, and integration surface |
| [pzfreo/draftwright](https://github.com/pzfreo/draftwright) | Drawing/document drafting workflow knowledge and possible tool | Audit scope and license |
| [springcraft-ai/springrep](https://github.com/springcraft-ai/springrep) | Code/repository search or engineering knowledge candidate | Determine project scope and license |
| [pzfreo/quiddity](https://github.com/pzfreo/quiddity) | Candidate knowledge/tool/skill source | Listed once; the supplied URL appeared more than once. Audit scope and license |
| [codersag/mechanical-mcp](https://github.com/codersag/mechanical-mcp) | Mechanical engineering MCP tools and skill workflows | Audit license, tool schemas, dependencies, and safety boundaries |
| [ClassicalFEA/M3D](https://github.com/ClassicalFEA/M3D) | FEA solver or method reference; possible solver adapter | Audit license, formulation, verification evidence, and supported models |
| [MystranSolver/MYSTRANSolver](https://github.com/MystranSolver/MYSTRANSolver) | Recheck existing MYSTRAN integration and add verified knowledge if useful | Already referenced in README; avoid duplicate vendoring or unsupported claims |
| [mohamed-i-mousa/Turblyze](https://github.com/mohamed-i-mousa/Turblyze) | Turbomachinery / flow analysis knowledge or tool candidate | Audit scope, license, dependencies, and validation evidence |

## Intended training workflow

The goal is for a training run to discover and process **all eligible sources in this inventory**, not to indiscriminately clone or train on every byte. A future implementation should be manifest-driven, repeatable, and report a per-source result. It should:

1. Read a version-controlled source manifest containing canonical URL, pinned commit/release, source type, declared license, allowed actions, expected files, and an owner-approved enable flag.
2. Download only enabled sources using bounded, retryable checkouts/downloads. Prefer pinned revisions and official release/data links; never use arbitrary SSH keys or credentials embedded in URLs.
3. Check license and access conditions before retaining or training on content. Require manual review for missing, ambiguous, noncommercial, copyleft, or externally hosted dataset terms. Paper access is not permission to redistribute its dataset or code.
4. Keep raw downloads in a temporary/cache directory outside the source tree. Do not commit raw datasets, model weights, secrets, or restricted material. Honor attribution, share-alike, privacy, and deletion requirements.
5. Extract eligible documentation/code into searchable knowledge with source URLs, revision, file path, and license provenance attached to every chunk. Exclude binaries, generated/build output, secrets, personal data, and irrelevant files.
6. Generate **candidate** tool adapters and skills only from audited interfaces. A model-generated adapter is not enabled automatically: require human review, schema validation, tests, and an explicit allowlist before execution.
7. Create training examples from verified tool executions and authorized data. Preserve source/derivation metadata; do not treat scraped code or model-generated answers as verified engineering truth. Keep private or restricted training outputs private.
8. Record a manifest/report for every run: downloaded, skipped (with reason), processed, examples generated, tests run, license decision, and source revision. Fail visibly on required-source errors; do not silently claim all sources were processed.
9. Run regression, license, secret-scanning, and safety checks before publishing datasets, packs, adapters, or model artifacts.

### Important engineering safeguards

- Downloading a repository is not equivalent to obtaining rights to copy its contents, train on them, or redistribute derived artifacts. Review license terms per repository and dataset.
- DNV/class-society material may be copyrighted or access-restricted. Only process materials with confirmed permission; do not fetch credentials or gated content as part of an unattended run.
- FEA/CAD outputs from candidate tools require independent validation against known benchmarks and a qualified engineering workflow before being presented as design approval.
- A repository may have no standalone dataset, may require authentication, or may be too large for each training run. The downloader should report these cases and use explicit cache/refresh policies rather than pretending every source is a dataset.

## Current implementation status

This document records the requested sources and desired workflow only. It does **not** add downloaders, integrations, tools, skills, training samples, or CI workflows. Those require separate implementation, license review, and validation. Existing ShipBrain capabilities should only be described as available where their implementation and tests confirm them.
