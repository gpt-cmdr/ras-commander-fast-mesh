# Mesh tags (v0)

Mesh tags let a HEC-RAS 7.x user describe a RAS2025-type conceptual mesh with ordinary 7.x
features. A tag is a bracketed group in the name of a breakline or refinement region, for example
`BreakLine Name=North bank [ch:A dl=25 nt=6]`. A sidecar file can carry the same tags without
renaming anything. `mesh --profile rascmdr-7x` reads the tags, builds the conceptual mesh (quad strips in
channels, constant-size arcs on high ground and divides, triangle or Cartesian regions elsewhere)
and meshes it with fast-mesh's RAS2025 region meshers. The result is a locked 7.x 2D area.

The mapping is fast-mesh's own. RAS2025 has no 7.x-to-conceptual-mesh mapping
([face-centric.md](face-centric.md#meshing-hec-ras-701-projects-directly)). The profile label is
**"RAS2025-type mesh for HEC-RAS 7.x, not an official equivalent"**, and its runs never report
`official_equivalent: true` ([profiles.md](profiles.md)).

Tags are read only by `rascmdr-7x`. For the same effective geometry features, untagged
`rascmdr-7x` and `ras2025-exact` produce the same mesh.

## Grammar

```text
name      = { text | tag | bracket } ;
tag       = "[" , ws* , kind , [ ":" , id ] , { ws+ , key , "=" , value } , ws* , "]" ;
kind      = "ch" | "hg" | "div" | "tri" | "cart" | "skip" ;   (* case-insensitive *)
id        = 1..16 of [A-Za-z0-9_-] ;                          (* case-sensitive *)
key       = "dl" | "nt" | "dt" | "ds" | "rep" | "w" | "dx" | "dy" | "g" | "rot" ;  (* case-insensitive *)
value     = decimal number: optional sign, digits, optional fraction, optional exponent ;
bracket   = "[" , any text without "]" , "]" ;   (* first word is not a kind: a label *)
ws        = " " | tab ;
```

- The name is trimmed before parsing. Text outside the tag is the user's label and has no meaning.
- A bracket group whose first word, which ends at a space, tab, `:` or `]`, is not a kind is part of the
  label. Examples are `[old]` and `[2019 survey]`. Such groups are recorded as
  `ignored_brackets`, and they are not errors.
- A bracket group whose first word is a kind must be a well-formed tag. Anything else is a typed
  error, and there is no silent fallback.
- A name carries at most one tag. Two tags in one name are a `tag-multiple` error.
- `ch` requires its `:<id>`; `[ch]` without one is a `tag-syntax` error. No other kind takes an id.
- Lengths are in project units (feet for US Customary, metres for SI), as is every 7.x spacing.
  `rot` is in degrees counter-clockwise. `g` is dimensionless.

### Kinds, keys and defaults

| Tag | Applies to | Keys (default) | Meaning |
|---|---|---|---|
| `[ch:<id> ...]` | breakline | `dl` (bank near spacing; if blank or 0, the area cell size), exactly one of `nt` or `dt` (neither given: `dt = dl`) | Bank of channel `<id>`. The two banks of one id bound a quad corridor. |
| `[hg ...]` | breakline | `ds` (near spacing, else area cell size); `rep` and `w` together (no strips) | High ground: a constant-size FollowExactly arc at `ds`. With `rep`/`w`, thin quad strips are added on both sides. |
| `[div ...]` | breakline | `ds` (near spacing, else area cell size) | Watershed divide: a constant-size FollowExactly arc. Cells do not straddle it. |
| `[tri ...]` | refinement region; 2D area (sidecar only) | `dx` (region min(dx, dy), area cell size for an area), `g` (0.3) | Triangle-paver region of size `dx`, stretch rate `g`. |
| `[cart ...]` | refinement region; 2D area (sidecar only) | `dx` (region or area dx), `dy` (`dx`), `rot` (0) | Cartesian region, `dx` by `dy`, rotated `rot` degrees. |
| `[skip]` | breakline, refinement region | none | Not meshed. The line or region is recorded and left out. |

Value domains (each violation is `tag-bad-value`): lengths are finite, greater than 0 and at most
1e6; `nt` is an integer from 1 to 200; `rep` is an integer from 1 to 8; `g` is from 0 to 2; `rot` is
finite. Each key may appear once per tag (`tag-duplicate-key`). A key that its kind does not
take is `tag-unknown-key`. Examples are `nt` on `[hg]` and an `<id>` on any kind but `ch`. A kind
on a feature it does not apply to is `tag-not-applicable`. An example is `[ch:A]` on a refinement
region.

### Channel banks

- **Pairing.** The banks of `<id>` are every tagged breakline with that id, matched case-sensitively.
  Exactly two breaklines (one part each) must carry it. One, three or more, or a multi-part bank is
  `channel-unpaired`.
- **Keys on either bank.** The keys of the two tags are merged. Different values for the same key
  are `tag-conflict`. `nt` and `dt` together (even split across the banks) are also
  `tag-conflict`. `dl` defaults per bank: the smaller of the two banks' near spacings.
- **Orientation.** Banks may be drawn in any direction. The second bank is reversed when reversing it
  gives the smaller sum of the two end-arc lengths (start-to-start plus end-to-end, against
  start-to-end plus end-to-start).
  The corridor ring follows one aligned bank and returns along the other. The planner swaps the
  aligned banks if needed to make the ring counterclockwise. In that ring, bank 1 is the forward
  bank. Banks that cross each other are `channel-banks-cross`. Banks closer than
  1% of `dl` end to end are `channel-degenerate`.
- **End arcs.** A straight end arc joins the two starts, and another joins the two ends. An end arc
  takes `nt` as its face count or `dt` as its spacing. A bank end within `0.5 dl` of another
  corridor's bank (or inside it) can form a **junction end**. Both banks must approach the
  receiving bank across the channel, and projection must leave a simple corridor with positive
  width. A valid junction omits the end arc and moves both ends to their nearest points on the
  receiving bank. Existing junction attachments stay on the receiving banks if their ends also
  snap. An end that is already an attachment point stays in place. If a snap is refused, the
  original end is retained.
- **Sizes.** Bank arcs get spacing `dl`. The quad region gets `max_size = dl` (RAS2025's primary
  size) and `dy = dt`, or the mean corridor width divided by `nt` (the secondary size).
- **Crossing lines.** A line that crosses the corridor from bank to bank splits it into
  consecutive quad regions. It is sized across the corridor like an end arc. Examples are an
  untagged breakline, an SA/2D connection and another corridor's bank. Every piece of the corridor
  between such lines is its own quad region. Its corners are the four nodes where its boundary
  changes from a bank to a cross line. The manifest counts resized cross arcs
  (`cross_arcs_resized`). Arcs that two quad regions would size differently keep the first size;
  these are counted under `cross_arc_conflicts`. Tagged high-ground and divide arcs retain their
  own spacing at corridor crossings. A different requested cross size is counted as a conflict.
  A split cross run shares `nt` across its pieces, with at least one face per piece.
  When the cross runs are longer than the banks, the quad generator matches their counts. Cross
  runs linked through such quads and through shared arcs (a dividing line between two quads) must
  reach one count. If their split totals differ anywhere in that chain, every run in it gets a
  spacing of run length / `nt` instead, so the generator can match them.
- **Segment cuts.** The planner measures bank 1 of the counterclockwise corridor. For a bank 1
  length of at least 40 `dl`, it proposes one cut per full 40 `dl`, spaced evenly along bank 1. Each
  cut is a straight arc from bank 1 to the nearest point of bank 2. A cut is skipped when it would
  cross a bank or leave the corridor, or when it lies within `2 dl` of a junction cross arc. Short
  quad regions keep RAS2025's harmonic map well conditioned on long, meandering channels. Cuts are
  recorded as `segment_cut` inferred arcs.
- **Banks along the perimeter.** A bank may leave the 2D area and come back. Perimeter pieces
  between two runs of the same bank then belong to that bank side.
- **Lines ending inside a corridor.** An untagged line piece that ends inside a corridor would be
  an internal arc of a quad region. After "Fix Conceptual Mesh", such pieces are removed until none
  is left. Each removed piece is recorded under `rejected`, and a warning (`line_dropped` in the
  validation, `derivation.lost_lines`) names its line. Tagged high ground and divides keep
  their spacing, and the enclosing face becomes a triangle-paver patch.

![A channel corridor: two tagged banks, the two inferred end arcs, quad cells](figures/mesh-tags-channel.svg)

### Junction patches

A planar face inside a corridor becomes a **triangle-paver patch** instead of a quad region when
any of these is true:

1. it lies inside two or more corridors (crossing or overlapping channels);
2. it is the face between the two **junction cross arcs** of a junction end. For each junction end on
   corridor `M`, a straight arc is added across `M`, from the snapped end point to the nearest
   point on `M`'s other bank. The face between a tributary's two cross arcs is the patch.
3. its boundary cannot be read as bank, cross line, bank, cross line (for example a lens between a
   bank and a line that crosses it twice). This rule also applies when a bank side runs more
   than 3 times the face's widest end from the other bank, as with a bank that loops out and back.
   A harmonic map over such a face folds. The reason records the boundary sequence found.

A patch has size `min(dl)` of the corridors involved, stretch rate 0.3 and recipe `Default()`.
Every patch is recorded with the rule (1, 2 or 3) that made it.

![A tributary corridor meeting a main corridor: junction cross arcs and the triangle patch](figures/mesh-tags-junction.svg)

### High-ground strips

`[hg ds=<len> rep=<n> w=<len>]` offsets the line by `w, 2w, ..., n w` on each side. The offsets use
mitred vertices, with a mitre limit of 4 `w`. Each pair of neighbouring lines bounds one strip row.
The pairs are the line and its first offset, then each offset and the next. A row is a quad corridor
with `dl = ds` and `nt = 1`. Its end arcs join the row's two lines at the line ends. This is the
RAS2025 analogue of 7.x near repeats. Strip rows keep their offset lines and caps at nearby
junctions. A collapsed centerline, intersecting offsets, or a row that extends outside the area
or into a hole is `strip-offset-invalid`.

![A high-ground line with two strip rows on each side](figures/mesh-tags-strips.svg)

### Untagged features

Untagged features keep the v1 mapping
([face-centric.md](face-centric.md#from-hec-ras-7x-geometry-no-json)). A breakline is an arc at its
near spacing. A refinement region is a triangle-paver region of min(dx, dy). The area is a
triangle-paver region at the area cell size. One difference: v1 merges a line lying within 1% of
the cell size of another line, or within 25% of the cell size of the perimeter, into it
([in part](face-centric.md#lines-merged-in-part) where the other line makes a detour). A tagged line is never
merged into an untagged line. Coincident portions of untagged lines keep the tagged spacing
and FollowExactly setting. Overlapping tagged arcs with incompatible controls or roles return
`tag-conflict`.

## Sidecar: `<geometry>.fastmesh.json`

`mesh --profile rascmdr-7x` reads `<geometry file>.fastmesh.json` (for example
`Muncie.g02.fastmesh.json`) next to the geometry when it exists. `--tags <file>` names another file.
This profile always derives from geometry and refuses `--conceptual`.

```json
{
  "schema": "fast-mesh-tags/v0",
  "breaklines": {
    "Road 1": "[hg ds=20]",
    "HighGround 1": "[hg ds=20 rep=1 w=10]"
  },
  "refinement_regions": {
    "Town": "[cart dx=40 rot=15]"
  },
  "areas": {
    "2D Interior Area": "[tri dx=60 g=0.25]"
  }
}
```

- Keys are feature names, compared after trimming, case-sensitively. Values follow the tag grammar
  above (the bracketed tag only). Literal duplicate keys and keys that match after trimming are
  `sidecar-duplicate-name`. `""` removes a name tag.
- A sidecar entry **overrides** the name tag of every feature with that name, and the manifest
  records `source: "sidecar"` for an applied tag. The override takes precedence even if the
  embedded tag is malformed. A name matching no effective feature in any selected area is
  `sidecar-unknown-name`.
  Unknown top-level keys or another schema are `sidecar-schema`. An unreadable file is
  `sidecar-io`.
- `areas` is the only way to tag a 2D area. 7.x area names are at most 16 bytes in the geometry HDF
  (below), too short for tags.

## Manifest records

Each meshed area's `areas[].derivation` (the derived conceptual JSON's `derivation`) carries a
`tags` object:

```jsonc
"tags": {
  "schema": "fast-mesh-tags/v0",
  "sidecar": {"path": "...", "sha256": "..."},          // or null
  "parsed": [{"feature": "breakline", "name": "North bank [ch:A dl=25 nt=6]",
              "source": "name", "tag": "[ch:A dl=25 nt=6]", "kind": "ch", "id": "A",
              "values": {"dl": 25, "nt": 6}, "effect": "channel A bank"}],
  "ignored_brackets": [{"feature": "breakline", "name": "Levee [old]", "text": "[old]"}],
  "channels": [{"id": "A", "banks": ["North bank ...", "South bank ..."], "reversed_bank": 2,
                "dl": 25, "nt": 6, "dt": null, "quad_regions": 3, "junction_ends": 0}],
  "inferred_arcs": [{"kind": "end_arc", "channel": "A", "end": "start", "length": 150.2},
                    {"kind": "junction_cross", "channel": "M", "from_channel": "T", "length": 98.0},
                    {"kind": "strip_offset", "line": "Levee 3", "side": "left", "row": 1}],
  "junction_patches": [{"channels": ["M", "T"], "rule": 2, "seed": [x, y], "cell_size": 25}],
  "rejected": [{"feature": "breakline", "name": "...", "tag": "[hg]", "reason": "outside the area"}]
}
```

`rejected` lists well-formed tags that had no effect: the feature is outside the area, a `[skip]`
on a feature already absent, or a line merged into the perimeter. Malformed tags are errors and
stop the run before anything is written.

## Typed errors

All tag errors are `input` errors (exit code of the CLI's input class). Each carries a code, the
feature kind and name, and the offending text.

| Code | When |
|---|---|
| `tag-syntax` | unclosed `[`, missing `=`, empty value, bad id characters, `[ch]` without an id, nested `[` inside a tag |
| `tag-unknown-key` | a key the kind does not take, or an id on a kind other than `ch` |
| `tag-duplicate-key` | a key twice in one tag |
| `tag-bad-value` | a value outside its domain |
| `tag-multiple` | two tags in one name |
| `tag-not-applicable` | a kind on the wrong feature (e.g. `[tri]` on a breakline) |
| `tag-conflict` | the two banks disagree on a key, `nt` and `dt` are both given, or overlapping tagged arcs have incompatible controls or roles |
| `channel-unpaired` | a channel id on 1 or more than 2 breaklines, or on a multi-part breakline |
| `channel-banks-cross` | a channel's banks intersect |
| `channel-degenerate` | a channel's banks coincide at an end |
| `strip-offset-invalid` | a strip centerline collapses, offsets intersect, or a row enters a hole or leaves the area |
| `segment-cut-budget` | candidate segment cuts exceed the area budget before generation |
| `sidecar-schema` | non-object root, wrong schema, or unknown key in the sidecar |
| `sidecar-duplicate-name` | a feature key repeated literally or after trimming in one section |
| `sidecar-unknown-name` | a sidecar name that matches no effective feature in any selected area |
| `sidecar-io` | the sidecar cannot be read |

## M0.2: which names survive HEC-RAS 7.0.1 (evidence)

**Method.** Muncie was extracted with RAS Commander 0.97.0 (`RasExamples.extract_project`) and
copied to a work folder. The original was not touched. Into the copy of `g02` we wrote:

- 21 probe breaklines with `GeomStorage.set_breaklines`;
- then 6 refinement regions with `GeomMesh.add_refinement_region`. On Windows, this method uses
  RAS Mapper's own `MeshRegions` layer through RasMapperLib.

Before the regions were added, the geometry was compiled with
`GeomPreprocessor.run_geometry_preprocessor("03")`. HEC-RAS 7.0.1 ran only through RAS Commander,
twice, and both runs succeeded. We read the names back from the text with
`GeomMesh.get_breakline_names` and from the HDF with `HdfBndry.get_breaklines` and
`GeomMesh.get_refinement_region_names`. RAS Mapper's mesh save (`GeomMesh.generate`) did not
run: RAS Commander's pre-mesh containment check refused Muncie's original `Road 1`, `HighGround 1`
and two lateral structures. Those features are less than one cell inside the perimeter, which is
unrelated to the names. The probe script (`m02_names.py`) and its evidence record
(`m02_preprocess_evidence.json`) are retained with the maintainers' qualification evidence,
outside this repository.

| Probe | Geometry text after compile | Geometry HDF after compile |
|---|---|---|
| Breakline names of 16, 31, 32, 33, 40, 64, 128, 200, 256 and 300 characters | unchanged | unchanged; the `Name` field is widened to the longest name (`S300`; the source file had `S32`) |
| `[ch:A dl=25 nt=6]`, `[hg ds=20 rep=2 w=5]`, `[div ds=50]`, `[tri dx=100 g=0.3]`, `[cart dx=40 dy=40 rot=30]`, `[skip]` | unchanged | unchanged |
| `Road; a,b = c [hg ds=10]` and ``q'"#\|/\<>@{}()&%$!~^`*+?`` | unchanged | unchanged |
| `  lead/trail spaces [hg]  ` | unchanged | leading and trailing spaces removed |
| `Ünïcödé [hg]` (UTF-8) | unchanged | each non-ASCII byte became `?` |
| Refinement region names of 17 to 64 characters (`[tri dx=25 g=0.2]`, `[cart dx=40 dy=25 rot=15]`, 32, 33, 40, 64) written by RAS Mapper's layer | (HDF only) | unchanged after RAS Mapper's write and after the compile; the `Name` field is `S64` |
| 2D area names | | `S16` in every example geometry HDF; not used for tags |

**Consequences for the grammar.** No practical length limit was found up to 300 characters for
breaklines or 64 for refinement regions. The keys stay short, so a full channel tag
(`[ch:A dl=25 nt=6]`, 17 characters) fits beside a label in a 32-byte field. Older tools may write
`S32`. The parser trims the name, so the HDF's space trimming does not matter. Tags use ASCII only.
Non-ASCII labels are allowed outside the tag, but they do not survive the HDF and must not be
relied on to match a sidecar. Every punctuation character tried survived, so the brackets,
`:` and `=` are safe.

## Status

v0, implemented by `mesh --profile rascmdr-7x` (M1: `src/face_centric/tags.rs` parser,
`src/face_centric/tagmap.rs` plan and face classification, `from701.rs` wiring). Example runs
on tagged copies of the HEC-RAS 7.0 examples (dry run and a written, locked area):

| Geometry | Tags | Cells (HEC original) | Cells (`rascmdr-7x`) | Quads | Junction patches | Validation errors | Time |
|---|---|---|---|---|---|---|---|
| Muncie `g02` | sidecar: `Road 1` `[hg ds=25]`, `HighGround 1` `[hg ds=25 rep=1 w=15]` | 5391 | 13397 | 140 (2 strip rows) | 0 | 0 | 1.3 s |
| BaldEagleCrkMulti2D `g02` | HEC's `GISData/MainChannelBanks.shp` added as `[ch:BE dl=100 dt=100]` banks | 28449 | 78093 | 8174 (35 quad regions, 35 segment cuts) | 4 (rule 3) | 0 | 6 s |

Those triangles use the area cell size (200 ft at BaldEagle), so the cell count is about 2.4 times
the 7.x square mesh. Matching cell counts and HEC-RAS 7.0.1 runs are M2.

In each figure, the left side is HEC's original mesh and the right side is the `rascmdr-7x` mesh.
Shaded cells are four-sided.

![BaldEagle g02: quad corridor along the tagged banks](figures/mesh-tags-demo-baldeagle-channel.png)
![BaldEagle g02 where untagged breaklines cross the channel: quads up to the crossings, triangle patches where lines cross a bank twice](figures/mesh-tags-demo-baldeagle-crossings.png)
![Muncie g02: HighGround 1 with one strip row on each side (sidecar tags)](figures/mesh-tags-demo-muncie-strips.png)
