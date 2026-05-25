# PROJECT BRIEF: LLM-Powered DNA Sequence Viewer

## Codename: GView (working title — rename before shipping)

---

## 1. WHAT WE'RE BUILDING

A web-based DNA/protein sequence viewer — comparable in viewer quality to SnapGene — with an LLM chat layer that can explain annotations, suggest cloning strategies, and answer molecular biology questions about the loaded sequence. The LLM layer is the differentiator; no existing viewer does this.

**This is NOT:**
- A SnapGene clone (no editing, no cloning simulation)
- A genome browser (not for whole chromosomes, BAM files, etc.)
- A Prokka/Bakta replacement (no annotation pipeline — we *display* annotations and *explain* them)

**This IS:**
- An interactive sequence viewer for plasmids/vectors and small genomes
- With a chat panel where users can ask questions about the loaded sequence
- Deployed as a simple web app, hostable on HuggingFace Spaces for free

---

## 2. TECH STACK (FINAL DECISIONS)

| Layer | Choice | License | Why chosen |
|-------|--------|---------|------------|
| **Framework** | Gradio 6 (with `gr.HTML` custom component) | Apache 2.0 | Single Python file, built-in chat interface, free HF Spaces hosting, `gr.HTML` supports full JS interactivity since Gradio 6 |
| **Viewer** | SeqViz (Lattice Automation) via CDN | MIT | Interactive circular + linear maps, GenBank/FASTA/SnapGene parsing, enzyme sites, click-to-select, zoom/pan. Best open-source JS viewer available |
| **Parsing (Python-side)** | Biopython | BSD | Rock-solid GenBank/FASTA/EMBL parsing, feature extraction, SeqRecord model |
| **LLM** | Claude Haiku (Anthropic API) | Commercial API | Cheap per-query, bio-literate, accurate for molecular biology explanations. Fallback: Gemini Flash |
| **Deployment** | HuggingFace Spaces | Free tier | One-command deploy via `gradio deploy`, free GPU-less hosting sufficient for this app |

### Why NOT these alternatives:

| Rejected | Reason |
|----------|--------|
| **DnaFeaturesViewer** | Renders static matplotlib images. No click-to-select, no hover tooltips, no zoom/pan. Not interactive — fails the "as good as SnapGene" requirement |
| **Open Vector Editor (OVE)** | Full-featured but extremely heavy (React + Redux). Overkill for a viewer, and the old repo is deprecated. Hard to embed in Gradio |
| **Streamlit** | Worse JS embedding support than Gradio 6. `st.components.v1.html()` is an iframe hack with poor bidirectional communication. Gradio's `gr.HTML` has native `trigger('change')` for JS→Python state sync |
| **GView/CGView** | Java-based, designed for prokaryotic whole-genome multi-track visualization. Overkill for plasmid-scale work and impossible to embed in a web app |
| **VectorBee** | Free but proprietary (VectorBuilder). Cannot fork, extend, or self-host |
| **pLannotate** | GPL licensed, Streamlit-based, focuses on annotation not viewing. Good reference but wrong base to build on |
| **PlasMapper 3.0** | Web server, not embeddable |

---

## 3. ARCHITECTURE

```
User uploads .gb / .fasta / pastes raw sequence
          │
          ▼
┌──────────────────────────────────────────────────┐
│  Gradio App (single Python file: app.py)         │
│                                                  │
│  ┌────────────────────────────────────────────┐  │
│  │  gr.File / gr.Textbox                      │  │
│  │  Upload GenBank/FASTA or paste sequence    │  │
│  └──────────────┬─────────────────────────────┘  │
│                 │                                 │
│                 ▼                                 │
│  ┌────────────────────────────────────────────┐  │
│  │  Python: Biopython parses → SeqRecord      │  │
│  │  Extracts: sequence, features, metadata    │  │
│  │  Serializes as JSON for JS viewer          │  │
│  └──────────────┬─────────────────────────────┘  │
│                 │                                 │
│        ┌────────┴────────┐                       │
│        ▼                 ▼                       │
│  ┌──────────────┐  ┌─────────────────────────┐   │
│  │  gr.HTML      │  │  gr.ChatInterface       │   │
│  │  (SeqViz JS)  │  │                         │   │
│  │               │  │  User: "What does this  │   │
│  │  - Circular   │  │   plasmid do?"          │   │
│  │    plasmid    │  │                         │   │
│  │    map        │  │  Python:                │   │
│  │  - Linear     │  │  1. Takes features +    │   │
│  │    sequence   │  │     sequence context    │   │
│  │    view       │  │  2. Sends to Claude     │   │
│  │  - Enzyme     │  │     Haiku API           │   │
│  │    cut sites  │  │  3. Streams response    │   │
│  │  - Click →    │  │     back to chat        │   │
│  │    trigger()  │  │                         │   │
│  │    sends      │  │  Context includes:      │   │
│  │    selection  │  │  - All feature names,   │   │
│  │    back to    │  │    types, locations     │   │
│  │    Python     │  │  - Selected feature     │   │
│  │               │  │    (if user clicked one)│   │
│  └──────────────┘  └─────────────────────────┘   │
└──────────────────────────────────────────────────┘
```

### Data flow in detail:

1. **Upload/paste** → `gr.File` accepts `.gb`, `.gbk`, `.fasta`, `.fa`, `.dna` files. `gr.Textbox` accepts pasted raw sequences.
2. **Parse** → Biopython's `SeqIO.read()` parses the file into a `SeqRecord`. Extract: `seq` (string), `features` (list of `{name, type, start, end, strand, color}`), `name`, `description`, `length`.
3. **Render** → Serialized JSON is passed as `value` to the `gr.HTML` component. `js_on_load` initializes SeqViz with: `window.seqviz.Viewer(element, {seq, annotations, name, viewer})`.
4. **Interact** → User clicks a feature in SeqViz → `js_on_load` captures the `onSelection` callback → updates `props.value.selectedFeature` → calls `trigger('change')` → Python receives the selection.
5. **Chat** → User types a question in `gr.ChatInterface`. Python constructs a prompt with: the full feature table as structured context + any currently selected feature + the user's question. Sends to Claude Haiku API. Streams response.

---

## 4. VIEWER COMPONENT: SeqViz DETAILS

### What SeqViz provides out of the box:
- **Circular plasmid map** with annotation arrows (directional)
- **Linear sequence view** with base-pair display
- **Annotation rendering** with colors, names, directionality (forward/reverse arrows)
- **Enzyme cut sites** overlay
- **Primer binding** display
- **Search** for motifs (regex or string)
- **Selection** — click a region, get start/end indices
- **View modes**: `"circular"`, `"linear"`, `"both"`, `"both_flip"`
- **File parsing** via companion `seqparse` package: GenBank, FASTA, SnapGene `.dna`, JBEI, SBOL

### SeqViz vanilla JS API (non-React usage):

```javascript
const viewer = window.seqviz.Viewer(element, {
  name: "pUC19",
  seq: "ATGCATGC...",
  annotations: [
    { start: 0, end: 22, name: "Promoter", direction: 1, color: "#4CAF50" },
    { start: 23, end: 273, name: "GFP", direction: 1, color: "#2196F3" },
  ],
  viewer: "both",          // circular + linear side by side
  showIndex: true,
  showComplement: true,
  onSelection: (selection) => {
    // selection = { start, end, clockwise, name, ... }
    // → send back to Python via trigger('change')
  },
});

// Re-render with new data:
viewer.setState({ seq: newSeq, annotations: newAnnotations });
```

### SeqViz npm/CDN info:
- npm package: `seqviz` (latest: 3.10.9)
- GitHub: https://github.com/Lattice-Automation/seqviz
- Demo: https://tools.latticeautomation.com/seqviz
- CDN: `https://unpkg.com/seqviz` (UMD build)
- Parser package: `seqparse` (separate, for file parsing outside SeqViz)

---

## 5. CRITICAL RISK: SeqViz CDN LOADING

### The risk:
SeqViz is a React component. The vanilla JS wrapper (`window.seqviz.Viewer()`) depends on React being available. When loaded via CDN into a `gr.HTML` component (which is essentially an iframe), we need to verify:

1. Does the UMD bundle at `https://unpkg.com/seqviz` still exist in the latest version?
2. Does it bundle React internally, or does it expect `window.React` and `window.ReactDOM` to exist?
3. Does it work inside Gradio's `gr.HTML` sandbox (iframe with scoped styles)?

### MANDATORY FIRST STEP — VERIFY BEFORE WRITING ANY APP CODE:

Create a bare HTML file that loads SeqViz and renders a test sequence:

```html
<!DOCTYPE html>
<html>
<head>
  <script src="https://unpkg.com/react@18/umd/react.production.min.js"></script>
  <script src="https://unpkg.com/react-dom@18/umd/react-dom.production.min.js"></script>
  <script src="https://unpkg.com/seqviz"></script>
</head>
<body>
  <div id="root" style="height: 500px; width: 100%;"></div>
  <script>
    window.seqviz.Viewer("root", {
      name: "Test Plasmid",
      seq: "ATGCATGCATGCATGCATGCATGCATGCATGCATGC",
      annotations: [
        { start: 0, end: 12, name: "Promoter", direction: 1, color: "#4CAF50" },
        { start: 12, end: 30, name: "CDS", direction: 1, color: "#2196F3" }
      ],
      viewer: "both"
    }).render();
  </script>
</body>
</html>
```

**If this works:** Proceed with the Gradio integration.

### FALLBACK LADDER (if CDN loading fails):

**Fallback 1 — Explicit React peer dependencies (most likely fix):**
Load React and ReactDOM via CDN before SeqViz. Three `<script>` tags:
```html
<script src="https://unpkg.com/react@18/umd/react.production.min.js"></script>
<script src="https://unpkg.com/react-dom@18/umd/react-dom.production.min.js"></script>
<script src="https://unpkg.com/seqviz"></script>
```
This is already included in the test HTML above.

**Fallback 2 — Build a custom UMD bundle (15 min one-time setup):**
If the published UMD build is broken or ESM-only:
```bash
mkdir seqviz-bundle && cd seqviz-bundle
npm init -y
npm install seqviz react react-dom
```
Create `index.js`:
```javascript
import { SeqViz } from "seqviz";
import React from "react";
import ReactDOM from "react-dom/client";

window.renderSeqViz = function(elementId, props) {
  const root = ReactDOM.createRoot(document.getElementById(elementId));
  root.render(React.createElement(SeqViz, props));
  return {
    update: (newProps) => root.render(React.createElement(SeqViz, newProps)),
    destroy: () => root.unmount()
  };
};
```
Bundle:
```bash
npx esbuild index.js --bundle --outfile=seqviz-bundle.js --format=iife --minify
```
Host `seqviz-bundle.js` as a static asset in the Gradio app. Load it with a single `<script>` tag. No CDN dependency, no React peer issue.

**Fallback 3 — Swap viewer entirely (nuclear option, unlikely needed):**
If SeqViz is fundamentally incompatible with Gradio's iframe sandbox:
- Use `seqparse` (same authors, standalone parser) for file parsing
- Render your own SVG plasmid map using raw JavaScript in `gr.HTML`
- Loses the polished interaction layer but gains zero dependencies
- Reference: DnaFeaturesViewer's circular rendering logic for the SVG geometry
- This is a significant amount of work — only do this if Fallbacks 1 and 2 both fail

**Fallback 4 — Swap framework instead of viewer (alternative nuclear option):**
If the problem is specifically Gradio's `gr.HTML` sandboxing:
- Move to Streamlit with `st.components.v1.html()` (iframe-based, less elegant but known to work with arbitrary JS)
- Or go full Next.js + FastAPI (more work, but SeqViz is native React so zero embedding issues)

---

## 6. GRADIO `gr.HTML` INTEGRATION PATTERN

### How Gradio 6's `gr.HTML` works:

```python
import gradio as gr

viewer = gr.HTML(
    value={"seq": "", "annotations": [], "name": "", "selectedFeature": None},
    html_template="""
        <div id="seqviz-root" style="height: 500px; width: 100%;"></div>
    """,
    css_template="""
        #seqviz-root { border: 1px solid #ddd; border-radius: 8px; }
    """,
    js_on_load="""
        // Load SeqViz scripts dynamically
        // Initialize viewer with props.value data
        // Wire onSelection to trigger('change')
    """
)
```

### Key `gr.HTML` API:
- `value` — Python dict passed to JS as `props.value`
- `html_template` — HTML string, `${value.fieldName}` interpolation
- `css_template` — scoped CSS
- `js_on_load` — JavaScript executed when component mounts. Has access to:
  - `element` — the DOM node
  - `props.value` — current value (read/write)
  - `trigger('change')` — sync `props.value` back to Python

### Bidirectional communication:
- **Python → JS:** Update `value` via Gradio event handlers → `gr.HTML` re-renders
- **JS → Python:** Modify `props.value` in `js_on_load` → call `trigger('change')` → Python `.change()` event fires

---

## 7. LLM INTEGRATION

### Prompt structure:

When the user asks a question in the chat panel, construct the prompt like this:

```
System: You are a molecular biology expert. You are looking at a DNA sequence
with the user. Answer questions about the sequence, its features, and suggest
experimental strategies. Be precise with positions and feature names.

Context — Loaded Sequence:
Name: {plasmid_name}
Length: {length} bp
Topology: {circular/linear}

Features:
| Name | Type | Start | End | Strand | Notes |
|------|------|-------|-----|--------|-------|
| T7 promoter | promoter | 1 | 20 | + | ... |
| GFP | CDS | 25 | 742 | + | ... |
| AmpR | CDS | 1500 | 2360 | - | ... |
| ...  | ...  | ...   | ... | ...    | ... |

{if user has selected a feature in the viewer:}
Currently selected: {feature_name} ({feature_type}, {start}-{end}, {strand})
Sequence: {feature_sequence}

User question: {user_message}
```

### LLM API call:

```python
import anthropic

client = anthropic.Anthropic(api_key=os.environ["ANTHROPIC_API_KEY"])

def chat_with_sequence(message, history, sequence_context):
    system_prompt = build_system_prompt(sequence_context)
    messages = format_history(history) + [{"role": "user", "content": message}]

    response = client.messages.create(
        model="claude-haiku-4-5-20251001",  # cheapest, bio-literate
        max_tokens=1024,
        system=system_prompt,
        messages=messages,
        stream=True
    )

    partial = ""
    for event in response:
        if event.type == "content_block_delta":
            partial += event.delta.text
            yield partial
```

### LLM cost estimate:
- Claude Haiku: ~$0.25/M input tokens, ~$1.25/M output tokens
- Typical query: ~2K input tokens (features table + question), ~500 output tokens
- Cost per query: ~$0.001 (one-tenth of a cent)
- 1000 queries/day = ~$1/day

### Fallback LLM options:
- **Gemini 2.0 Flash** — free tier available, slightly less bio-accurate
- **Groq (Llama 3)** — fast, free tier, but weaker on biology
- **Local model via Ollama** — zero cost, but requires user to run locally

### API key management:
- Store as `ANTHROPIC_API_KEY` environment variable
- On HF Spaces: use Secrets (Settings → Repository secrets)
- Never hardcode in source

---

## 8. INPUT FORMAT HANDLING

### Primary format: GenBank (.gb, .gbk)
- Richest format — contains sequence + annotations + metadata
- Most SnapGene users export to GenBank
- Biopython: `SeqIO.read(file, "genbank")`

### Secondary format: FASTA (.fasta, .fa)
- Sequence only, no annotations
- For FASTA input: display the raw sequence in the viewer, no feature arrows
- LLM can still answer questions about the raw sequence (ORF finding, GC content, etc.)
- Biopython: `SeqIO.read(file, "fasta")`

### Stretch goal: SnapGene .dna files
- Binary format, partially documented
- `seqparse` (SeqViz's companion package) can parse `.dna` files in JS
- Alternative: `snapgene_reader` Python package (pip installable) can parse server-side
- Implement after core GenBank/FASTA flow works

### Parsing safety:

```python
from Bio import SeqIO
import io

def parse_sequence(file_content, filename):
    """Parse uploaded file, return standardized dict for the viewer."""
    ext = filename.lower().rsplit(".", 1)[-1]

    format_map = {
        "gb": "genbank", "gbk": "genbank", "genbank": "genbank",
        "fa": "fasta", "fasta": "fasta",
        "embl": "embl",
    }

    fmt = format_map.get(ext)
    if not fmt:
        raise ValueError(f"Unsupported format: .{ext}")

    try:
        record = SeqIO.read(io.StringIO(file_content), fmt)
    except Exception as e:
        raise ValueError(f"Failed to parse {filename}: {e}")

    annotations = []
    for feat in record.features:
        if feat.type in ("source", "gene"):  # skip noise
            continue
        annotations.append({
            "name": feat.qualifiers.get("label", [feat.type])[0],
            "type": feat.type,
            "start": int(feat.location.start),
            "end": int(feat.location.end),
            "direction": 1 if feat.location.strand == 1 else -1,
            "color": FEATURE_COLORS.get(feat.type, "#999999"),
        })

    return {
        "name": record.name or record.id or filename,
        "description": record.description,
        "seq": str(record.seq),
        "length": len(record.seq),
        "annotations": annotations,
        "is_circular": "topology" in record.annotations
            and record.annotations["topology"] == "circular",
    }

# Standard color map for feature types
FEATURE_COLORS = {
    "CDS": "#4CAF50",
    "promoter": "#FF9800",
    "terminator": "#F44336",
    "rep_origin": "#9C27B0",
    "misc_feature": "#607D8B",
    "regulatory": "#FF5722",
    "primer_bind": "#00BCD4",
    "RBS": "#FFEB3B",
    "enhancer": "#E91E63",
}
```

---

## 9. FILE STRUCTURE

```
gview/
├── app.py                  # Main Gradio app (single file, all logic)
├── requirements.txt        # biopython, gradio, anthropic
├── README.md               # Project description + usage
├── CLAUDE.md               # → Symlink or copy of this file (for Claude Code)
├── test_seqviz.html        # Bare HTML test file (STEP 1: verify CDN works)
├── examples/
│   ├── pUC19.gb            # Example GenBank file for testing
│   ├── pET28a.gb           # Another common plasmid
│   └── gfp.fasta           # Simple FASTA for testing
└── assets/                 # Only needed if Fallback 2 is required
    └── seqviz-bundle.js    # Custom-built SeqViz UMD bundle (if CDN fails)
```

### requirements.txt:
```
gradio>=6.0
biopython>=1.83
anthropic>=0.40.0
```

---

## 10. IMPLEMENTATION ORDER

### Phase 0: Verify SeqViz CDN (30 minutes)
- [ ] Create `test_seqviz.html` with the test code from Section 5
- [ ] Open in browser, confirm circular + linear maps render
- [ ] Test `onSelection` callback fires when clicking features
- [ ] If fails: execute Fallback 1, then 2, then reassess
- **DO NOT proceed to Phase 1 until this works**

### Phase 1: Bare Gradio + SeqViz viewer (2-3 hours)
- [ ] Create `app.py` with `gr.File` upload + `gr.HTML` viewer
- [ ] Wire Biopython parsing: upload → parse → JSON → SeqViz renders
- [ ] Confirm interactive features work inside `gr.HTML`
- [ ] Test with `pUC19.gb` example file
- [ ] Add raw sequence paste via `gr.Textbox` as alternative input

### Phase 2: LLM chat integration (1-2 hours)
- [ ] Add `gr.ChatInterface` alongside the viewer
- [ ] Build the system prompt with feature table context
- [ ] Wire Claude Haiku API with streaming
- [ ] Pass selected feature (from SeqViz click) into chat context
- [ ] Test: "What does this plasmid do?", "Explain the AmpR gene", "Where should I cut for cloning into pET28a?"

### Phase 3: Polish (1-2 hours)
- [ ] Feature color coding by type
- [ ] View mode toggle (circular / linear / both)
- [ ] Error handling for malformed files
- [ ] Loading states
- [ ] Mobile responsiveness (Gradio handles most of this)

### Phase 4: Deploy (30 minutes)
- [ ] Add `ANTHROPIC_API_KEY` to HF Spaces secrets
- [ ] `gradio deploy` or push to HF repo
- [ ] Test on HF Spaces
- [ ] Share link

### Phase 5: Stretch goals (future)
- [ ] SnapGene `.dna` file support
- [ ] ORF detection and display
- [ ] Restriction enzyme site overlay with selectable enzymes
- [ ] Primer design suggestions via LLM
- [ ] Export annotated GenBank file
- [ ] Multi-sequence support (FASTA with multiple records)

---

## 11. SAFETY NETS & FALLBACK MATRIX

This section summarizes every risk and its mitigation. Consult this when something breaks.

### Module: SeqViz Viewer

| Risk | Likelihood | Fallback |
|------|-----------|----------|
| UMD bundle missing from unpkg | Low | Build custom bundle with esbuild (Fallback 2, Section 5) |
| React peer dependency not bundled | Medium | Load React/ReactDOM via CDN explicitly (Fallback 1, Section 5) |
| SeqViz incompatible with Gradio iframe sandbox | Low | Try Streamlit `st.components.v1.html()` or go full Next.js (Fallback 4) |
| SeqViz `onSelection` doesn't fire in iframe | Low | Use `window.postMessage()` as alternative communication channel |
| SeqViz rendering breaks on large sequences (>50kb) | Medium | Chunk the linear view, keep circular view for overview only |
| SeqViz library abandoned/unmaintained | Low (last update Oct 2024) | Fork and maintain, or swap to custom SVG renderer (Fallback 3) |

### Module: Gradio `gr.HTML`

| Risk | Likelihood | Fallback |
|------|-----------|----------|
| `gr.HTML` JS execution restricted in HF Spaces | Low | Test on Spaces early; if blocked, self-host on Railway/Render |
| `trigger('change')` state sync unreliable | Low | Use `window.parent.postMessage()` as backup channel |
| `gr.HTML` re-renders destroy SeqViz state | Medium | Cache viewer instance in `window._seqvizViewer`, only call `setState()` on updates, don't re-instantiate |
| Gradio version incompatibility | Low | Pin `gradio>=6.0,<7.0` in requirements |

### Module: Biopython Parsing

| Risk | Likelihood | Fallback |
|------|-----------|----------|
| GenBank file has non-standard features | Medium | Wrap parsing in try/except, show partial results + warning |
| Multi-record GenBank file | Medium | Use `SeqIO.parse()` (iterator) instead of `SeqIO.read()`, take first record, warn user |
| FASTA with no features | Expected | Display sequence only, inform user that GenBank provides richer annotation |
| File encoding issues (non-UTF8) | Low | Try `chardet` detection, fall back to latin-1 |
| Very large files (>10MB) | Low | Set `gr.File(file_count="single", max_size=10)` limit, warn user |

### Module: LLM (Claude Haiku)

| Risk | Likelihood | Fallback |
|------|-----------|----------|
| API key not set / invalid | User error | Check at startup, show clear error message with setup instructions |
| API rate limit hit | Low for single user | Implement simple retry with exponential backoff |
| Haiku gives inaccurate bio information | Low-Medium | Add disclaimer: "AI-generated explanation — verify experimentally". Include feature coordinates so user can cross-reference |
| API cost unexpectedly high | Low | Cap at 2048 output tokens per response. Add token counter in UI (optional) |
| Anthropic API down | Rare | Show cached "API unavailable" message, viewer still works without chat |
| Want to support offline / no API key | Stretch | Add Ollama local model option as alternative backend |

### Module: Deployment (HF Spaces)

| Risk | Likelihood | Fallback |
|------|-----------|----------|
| HF Spaces cold start too slow | Medium | Use persistent Spaces (paid) or add loading indicator |
| Free tier resource limits | Low for this app | App is CPU-only, no GPU needed. Fits in free tier |
| CDN scripts blocked by HF CSP headers | Low | Host JS files as static assets in the repo instead of CDN |

---

## 12. EXAMPLE QUERIES THE LLM SHOULD HANDLE

These are the kinds of questions users will ask. Use them for testing:

**General plasmid understanding:**
- "What does this plasmid do?"
- "Summarize all the features on this vector"
- "Is this a high-copy or low-copy plasmid?"

**Feature-specific:**
- "What is the T7 promoter and why is it used here?"
- "Explain the AmpR resistance gene"
- "What's the difference between this ori and a pBR322 ori?"

**Cloning strategy:**
- "Where should I cut to insert a gene between the promoter and terminator?"
- "Which restriction enzymes have unique sites in this plasmid?"
- "Can I clone a 3kb insert into this vector?"

**Troubleshooting:**
- "Why might my protein not express from this construct?"
- "Is there a potential read-through from the upstream promoter?"
- "Could the GC content of my insert cause problems?"

---

## 13. NAMING & BRANDING

Working title is "GView" but this conflicts with the existing GView (Java genome viewer from University of Alberta). Rename before public release. Suggestions to consider:

- SeqChat
- PlasmidAI
- VectorLens
- GenExplain
- SeqSense

Pick something that signals: viewer + AI/intelligence + biology.

---

## 14. KEY RESOURCES & LINKS

| Resource | URL |
|----------|-----|
| SeqViz GitHub | https://github.com/Lattice-Automation/seqviz |
| SeqViz npm | https://www.npmjs.com/package/seqviz |
| SeqViz demo | https://tools.latticeautomation.com/seqviz |
| SeqViz vanilla JS docs | See README "Viewer without React" section |
| seqparse (parser) | https://www.npmjs.com/package/seqparse |
| Gradio `gr.HTML` guide | https://www.gradio.app/guides/custom-HTML-components |
| Gradio `gr.HTML` blog (examples) | https://huggingface.co/blog/gradio-html-one-shot-apps |
| Gradio ChatInterface | https://www.gradio.app/guides/creating-a-chatbot-fast |
| Biopython SeqIO | https://biopython.org/wiki/SeqIO |
| Claude Haiku API | https://docs.anthropic.com/en/docs/about-claude/models |
| pLannotate (reference) | https://github.com/mmcguffi/pLannotate |
| DnaFeaturesViewer (reference) | https://github.com/Edinburgh-Genome-Foundry/DnaFeaturesViewer |
| awesome-genome-visualization | https://github.com/cmdcolin/awesome-genome-visualization |

---

*Generated from planning session, May 2026. All architecture decisions are final unless a fallback is triggered during Phase 0 verification.*
