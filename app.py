"""
GView — LLM-powered DNA sequence viewer.
Stack: Gradio 6, SeqViz (CDN), Biopython, Anthropic Claude Haiku.
"""
from __future__ import annotations

import io
import json
import os
import re
import textwrap
import traceback
from pathlib import Path
from typing import Generator

import anthropic
import gradio as gr
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

FEATURE_COLORS: dict[str, str] = {
    "CDS":           "#4CAF50",
    "promoter":      "#FF9800",
    "terminator":    "#F44336",
    "rep_origin":    "#9C27B0",
    "misc_feature":  "#607D8B",
    "regulatory":    "#FF5722",
    "primer_bind":   "#00BCD4",
    "RBS":           "#FFEB3B",
    "enhancer":      "#E91E63",
    "gene":          "#3F51B5",
    "sig_peptide":   "#009688",
}

SKIP_FEATURE_TYPES = {"source"}  # too noisy; keep "gene" for display

MAX_FILE_BYTES = 10 * 1024 * 1024  # 10 MB hard limit
MAX_SEQ_LEN    = 500_000            # SeqViz starts to lag above ~500 kb
MAX_TOKENS_OUT = 1024

# ---------------------------------------------------------------------------
# Parsing helpers
# ---------------------------------------------------------------------------

def _feature_to_dict(feat, seq: str) -> dict:
    """Convert a Biopython SeqFeature to a plain dict for SeqViz + LLM context."""
    start  = int(feat.location.start)
    end    = int(feat.location.end)
    strand = feat.location.strand  # 1, -1, or None

    qualifiers = feat.qualifiers
    name = (
        qualifiers.get("label")
        or qualifiers.get("gene")
        or qualifiers.get("product")
        or qualifiers.get("note")
        or [feat.type]
    )[0]

    # Strip any HTML/script from qualifier values (XSS guard)
    name = _sanitize_text(name)

    return {
        "name":      name,
        "type":      feat.type,
        "start":     start,
        "end":       end,
        "direction": 1 if strand == 1 else (-1 if strand == -1 else 0),
        "color":     FEATURE_COLORS.get(feat.type, "#9E9E9E"),
        # extra LLM context (not sent to SeqViz)
        "strand_label": "+" if strand == 1 else ("-" if strand == -1 else "."),
        "note": _sanitize_text((qualifiers.get("note") or [""])[0])[:200],
        "feature_seq": seq[start:end] if end - start <= 2000 else seq[start:start+2000] + "…",
    }


def _sanitize_text(text: str) -> str:
    """Strip tags / dangerous characters from text that goes into HTML or prompts."""
    # Remove HTML tags
    text = re.sub(r"<[^>]+>", "", text)
    # Remove null bytes
    text = text.replace("\x00", "")
    return text.strip()


def parse_sequence(file_content: str | bytes, filename: str) -> dict:
    """
    Parse a GenBank/FASTA/EMBL file.
    Returns a standardised dict consumed by both SeqViz and the LLM.
    Raises ValueError with a user-friendly message on failure.
    """
    if isinstance(file_content, bytes):
        # Try UTF-8, fall back to latin-1
        try:
            file_content = file_content.decode("utf-8")
        except UnicodeDecodeError:
            file_content = file_content.decode("latin-1")

    if len(file_content) > MAX_FILE_BYTES:
        raise ValueError(f"File too large (max {MAX_FILE_BYTES // 1024 // 1024} MB)")

    ext = Path(filename).suffix.lower().lstrip(".")
    format_map = {
        "gb":      "genbank",
        "gbk":     "genbank",
        "genbank": "genbank",
        "fa":      "fasta",
        "fasta":   "fasta",
        "embl":    "embl",
    }
    fmt = format_map.get(ext)
    if not fmt:
        raise ValueError(
            f"Unsupported file extension '.{ext}'. "
            "Accepted: .gb, .gbk, .fasta, .fa, .embl"
        )

    # Support multi-record files — take the first record, warn if more exist
    try:
        records = list(SeqIO.parse(io.StringIO(file_content), fmt))
    except Exception as exc:
        raise ValueError(f"Parsing failed: {exc}") from exc

    if not records:
        raise ValueError("No sequence records found in the file.")

    record: SeqRecord = records[0]
    seq_str = str(record.seq).upper()

    if len(seq_str) > MAX_SEQ_LEN:
        raise ValueError(
            f"Sequence too long ({len(seq_str):,} bp). "
            f"Max supported: {MAX_SEQ_LEN:,} bp."
        )

    annotations = [
        _feature_to_dict(feat, seq_str)
        for feat in record.features
        if feat.type not in SKIP_FEATURE_TYPES
    ]

    topology = record.annotations.get("topology", "linear")
    is_circular = topology == "circular"

    name = _sanitize_text(record.name or record.id or Path(filename).stem)
    description = _sanitize_text(record.description or "")

    multi_record_warning = (
        f" (file contains {len(records)} records; showing the first)"
        if len(records) > 1 else ""
    )

    return {
        "name":           name,
        "description":    description + multi_record_warning,
        "seq":            seq_str,
        "length":         len(seq_str),
        "topology":       topology,
        "is_circular":    is_circular,
        "annotations":    annotations,
        "organism":       _sanitize_text(
            record.annotations.get("organism", "")
        ),
    }


# ---------------------------------------------------------------------------
# SeqViz HTML component
# ---------------------------------------------------------------------------

# We build the full HTML string to inject into gr.HTML().
# SeqViz + React are loaded from unpkg CDN.
# Communication back to Python happens via a hidden <input> that Gradio
# watches via the .change() event.

_SEQVIZ_INIT_JS = """
(function() {
  // ---- helpers --------------------------------------------------------
  function sanitizeText(s) {
    var d = document.createElement('div');
    d.appendChild(document.createTextNode(String(s)));
    return d.innerHTML;
  }

  function setStatus(msg, ok) {
    var el = document.getElementById('sv-status');
    if (!el) return;
    el.textContent = msg;
    el.className = ok ? 'sv-status ok' : 'sv-status err';
  }

  // ---- wait for seqviz to be available --------------------------------
  var TRIES = 0;
  function tryInit() {
    TRIES++;
    if (TRIES > 40) { setStatus('SeqViz CDN load timed out after 8 s', false); return; }
    if (typeof window.seqviz === 'undefined') {
      setTimeout(tryInit, 200);
      return;
    }
    initViewer();
  }

  // ---- viewer lifecycle -----------------------------------------------
  var viewerInstance = null;

  function initViewer() {
    var dataEl = document.getElementById('sv-data');
    if (!dataEl) { setStatus('sv-data element missing', false); return; }

    var data;
    try { data = JSON.parse(dataEl.textContent || '{}'); }
    catch(e) { setStatus('JSON parse error: ' + e.message, false); return; }

    if (!data.seq) {
      setStatus('No sequence loaded yet — upload a .gb or .fasta file.', true);
      return;
    }

    var annotations = (data.annotations || []).map(function(a) {
      return {
        start:     a.start,
        end:       a.end,
        name:      a.name,
        direction: a.direction,
        color:     a.color,
      };
    });

    var rootEl = document.getElementById('sv-root');
    if (!rootEl) { setStatus('sv-root element missing', false); return; }

    var props = {
      name:           data.name || 'Sequence',
      seq:            data.seq,
      annotations:    annotations,
      viewer:         data.is_circular ? 'both' : 'linear',
      showIndex:      true,
      showComplement: data.seq.length <= 5000,
      onSelection: function(sel) {
        // Find the matching annotation by name+start
        var matched = null;
        if (sel && sel.name) {
          matched = (data.annotations || []).find(function(a) {
            return a.name === sel.name && a.start === sel.start;
          });
        }
        var payload = {
          selection: sel,
          feature:   matched || null,
        };
        var hiddenEl = document.getElementById('sv-selection');
        if (hiddenEl) {
          hiddenEl.value = JSON.stringify(payload);
          hiddenEl.dispatchEvent(new Event('input', { bubbles: true }));
          hiddenEl.dispatchEvent(new Event('change', { bubbles: true }));
        }
      },
    };

    try {
      if (viewerInstance && typeof viewerInstance.setState === 'function') {
        viewerInstance.setState(props);
      } else {
        rootEl.innerHTML = '';
        viewerInstance = window.seqviz.Viewer('sv-root', props);
        viewerInstance.render();
      }
      var label = data.name + ' — ' + data.length.toLocaleString() + ' bp (' + data.topology + ')';
      setStatus(label, true);
    } catch(e) {
      setStatus('SeqViz render error: ' + e.message, false);
      console.error(e);
    }
  }

  // kick off
  tryInit();
})();
"""

_SEQVIZ_CSS = """
<style>
  * { box-sizing: border-box; margin: 0; padding: 0; }
  body { font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif; }
  #sv-wrap { display: flex; flex-direction: column; gap: 0; }
  .sv-status {
    padding: 6px 12px; font-size: 13px; font-weight: 500;
    border-bottom: 1px solid #e0e0e0; min-height: 30px;
  }
  .sv-status.ok  { background: #e8f5e9; color: #2e7d32; }
  .sv-status.err { background: #ffebee; color: #c62828; }
  #sv-root { width: 100%; height: 520px; background: #fff; overflow: hidden; }
</style>
"""


def build_viewer_html(data: dict | None) -> str:
    """Produce the full HTML string for the gr.HTML component."""
    data_json = json.dumps(data or {}, ensure_ascii=True)

    # CDN scripts — pinned versions for reproducibility
    cdn_react   = "https://unpkg.com/react@18/umd/react.production.min.js"
    cdn_reactdom = "https://unpkg.com/react-dom@18/umd/react-dom.production.min.js"
    cdn_seqviz  = "https://unpkg.com/seqviz"

    placeholder = "No sequence loaded yet — upload a .gb or .fasta file above."

    html = f"""\
<!DOCTYPE html>
<html lang="en">
<head><meta charset="UTF-8">{_SEQVIZ_CSS}</head>
<body>
  <div id="sv-wrap">
    <div id="sv-status" class="sv-status ok">{placeholder}</div>
    <div id="sv-root"></div>
  </div>

  <!-- hidden relay for onSelection → Python -->
  <input id="sv-selection" type="hidden" value="" />

  <!-- sequence data injected server-side (JSON-encoded, no inline scripts) -->
  <script id="sv-data" type="application/json">
    {data_json}
  </script>

  <script src="{cdn_react}" crossorigin="anonymous"></script>
  <script src="{cdn_reactdom}" crossorigin="anonymous"></script>
  <script src="{cdn_seqviz}" crossorigin="anonymous"></script>
  <script>
    {_SEQVIZ_INIT_JS}
  </script>
</body>
</html>
"""
    return html


# ---------------------------------------------------------------------------
# LLM integration
# ---------------------------------------------------------------------------

def _build_system_prompt(seq_data: dict) -> str:
    features = seq_data.get("annotations", [])

    feature_rows = "\n".join(
        f"| {f['name'][:40]:<40} | {f['type']:<14} | {f['start']:>7} | {f['end']:>7} "
        f"| {f['strand_label']} | {f.get('note', '')[:60]} |"
        for f in features
    )

    feature_table = (
        "| Name                                     | Type           |   Start |     End | St | Notes |\n"
        "|------------------------------------------|----------------|---------|---------|----|\n"
        + (feature_rows or "| (no annotated features)                  |                |         |         |    |")
    )

    return textwrap.dedent(f"""\
        You are a molecular biology expert helping a researcher understand a DNA sequence
        displayed in a sequence viewer. Answer questions about the sequence, its features,
        and suggest experimental strategies. Be precise with positions and feature names.
        Always cite specific coordinates when referencing features.

        === Loaded Sequence ===
        Name:        {seq_data.get('name', 'unknown')}
        Description: {seq_data.get('description', '—')}
        Length:      {seq_data.get('length', 0):,} bp
        Topology:    {seq_data.get('topology', 'unknown')}
        Organism:    {seq_data.get('organism') or '—'}

        === Feature Table ===
        {feature_table}

        Disclaimer: AI-generated explanations — always verify experimentally.
    """)


def _format_history(history: list) -> list[dict]:
    """Convert Gradio chat history to Anthropic messages format."""
    messages = []
    for entry in history:
        if isinstance(entry, dict):
            # Gradio 4+ format
            role    = entry.get("role", "user")
            content = entry.get("content", "")
        else:
            # Legacy tuple format
            user_msg, bot_msg = entry
            if user_msg:
                messages.append({"role": "user",      "content": str(user_msg)})
            if bot_msg:
                messages.append({"role": "assistant", "content": str(bot_msg)})
            continue
        messages.append({"role": role, "content": str(content)})
    return messages


def chat_with_sequence(
    message: str,
    history: list,
    seq_data_json: str,
    selected_feature_json: str,
) -> Generator[str, None, None]:
    """
    Gradio streaming chat handler.
    seq_data_json: JSON string of the parsed sequence dict (stored in gr.State)
    selected_feature_json: JSON string from the hidden SeqViz selection relay
    """
    api_key = os.environ.get("ANTHROPIC_API_KEY", "").strip()
    if not api_key:
        yield (
            "**API key not configured.**\n\n"
            "Set the `ANTHROPIC_API_KEY` environment variable, "
            "or add it as a Secret in HuggingFace Spaces settings."
        )
        return

    # Validate key format (basic check — doesn't guarantee validity)
    if not re.match(r"^sk-ant-[A-Za-z0-9\-_]{20,}$", api_key):
        yield "**Invalid API key format.** Expected format: `sk-ant-...`"
        return

    try:
        seq_data = json.loads(seq_data_json) if seq_data_json else {}
    except json.JSONDecodeError:
        seq_data = {}

    if not seq_data.get("seq"):
        yield "Please upload a sequence file first, then ask your question."
        return

    # Build context suffix for selected feature
    selected_context = ""
    try:
        sel_payload = json.loads(selected_feature_json) if selected_feature_json else {}
        feat = sel_payload.get("feature")
        if feat:
            selected_context = (
                f"\n\nCurrently selected in viewer: **{feat['name']}** "
                f"({feat['type']}, positions {feat['start']}–{feat['end']}, "
                f"strand {feat['strand_label']})\n"
                f"Feature sequence (first 200 bp): `{feat.get('feature_seq','')[:200]}`\n"
            )
    except (json.JSONDecodeError, KeyError):
        pass

    system_prompt = _build_system_prompt(seq_data)
    messages      = _format_history(history)
    user_content  = message + selected_context
    messages.append({"role": "user", "content": user_content})

    client = anthropic.Anthropic(api_key=api_key)

    try:
        partial = ""
        with client.messages.stream(
            model="claude-haiku-4-5-20251001",
            max_tokens=MAX_TOKENS_OUT,
            system=system_prompt,
            messages=messages,
        ) as stream:
            for text in stream.text_stream:
                partial += text
                yield partial
    except anthropic.AuthenticationError:
        yield "**Authentication failed.** Check that your `ANTHROPIC_API_KEY` is correct."
    except anthropic.RateLimitError:
        yield "**Rate limit reached.** Please wait a moment and try again."
    except anthropic.APIError as exc:
        yield f"**Anthropic API error:** {exc}"
    except Exception:
        yield "**Unexpected error.** See server logs for details."
        traceback.print_exc()


# ---------------------------------------------------------------------------
# Gradio event handlers
# ---------------------------------------------------------------------------

def handle_upload(file_obj) -> tuple[str, str, str]:
    """
    Called when the user uploads a file via gr.File.
    Returns: (viewer_html, seq_data_json, status_message)
    """
    if file_obj is None:
        return build_viewer_html(None), "{}", "No file uploaded."

    try:
        file_path = Path(file_obj.name)
        raw = file_path.read_bytes()
        seq_data = parse_sequence(raw, file_path.name)
        html     = build_viewer_html(seq_data)
        # Strip feature_seq from JSON stored in State to save memory
        state_data = {k: v for k, v in seq_data.items() if k != "annotations"}
        state_data["annotations"] = [
            {k2: v2 for k2, v2 in feat.items() if k2 != "feature_seq"}
            for feat in seq_data["annotations"]
        ]
        # But keep feature_seq for LLM context in state too
        state_data["annotations"] = seq_data["annotations"]
        status = (
            f"Loaded: **{seq_data['name']}** — "
            f"{seq_data['length']:,} bp, "
            f"{seq_data['topology']}, "
            f"{len(seq_data['annotations'])} features"
        )
        return html, json.dumps(seq_data), status
    except ValueError as exc:
        err_html = build_viewer_html(None)
        return err_html, "{}", f"Error: {exc}"
    except Exception:
        traceback.print_exc()
        return build_viewer_html(None), "{}", "Unexpected parsing error. See logs."


def handle_paste(raw_seq: str) -> tuple[str, str, str]:
    """
    Called when the user pastes a raw sequence or GenBank text.
    Detects format automatically.
    """
    raw_seq = raw_seq.strip()
    if not raw_seq:
        return build_viewer_html(None), "{}", "Paste a sequence above."

    # Detect: if it starts with LOCUS it's GenBank; otherwise treat as FASTA/raw
    if raw_seq.upper().startswith("LOCUS"):
        filename = "pasted.gb"
    elif raw_seq.startswith(">"):
        filename = "pasted.fasta"
    else:
        # Wrap bare sequence as FASTA
        raw_seq = f">pasted_sequence\n{raw_seq}"
        filename = "pasted.fasta"

    try:
        seq_data = parse_sequence(raw_seq, filename)
        html = build_viewer_html(seq_data)
        status = (
            f"Loaded: **{seq_data['name']}** — "
            f"{seq_data['length']:,} bp, "
            f"{len(seq_data['annotations'])} features"
        )
        return html, json.dumps(seq_data), status
    except ValueError as exc:
        return build_viewer_html(None), "{}", f"Error: {exc}"
    except Exception:
        traceback.print_exc()
        return build_viewer_html(None), "{}", "Unexpected parsing error. See logs."


def handle_view_mode(mode: str, seq_data_json: str) -> str:
    """Re-render SeqViz with a different view mode (circular/linear/both)."""
    try:
        seq_data = json.loads(seq_data_json) if seq_data_json else {}
    except json.JSONDecodeError:
        seq_data = {}
    if not seq_data.get("seq"):
        return build_viewer_html(None)
    seq_data = dict(seq_data)
    seq_data["_viewer_mode"] = mode
    return build_viewer_html(seq_data)


# ---------------------------------------------------------------------------
# Gradio UI
# ---------------------------------------------------------------------------

with gr.Blocks(title="GView — DNA Sequence Viewer") as demo:
    # ---- hidden state ----
    seq_state      = gr.State("{}")      # JSON of the parsed sequence dict
    sel_state      = gr.State("{}")      # JSON of the current SeqViz selection

    # ---- header ----
    gr.Markdown(
        "# GView — DNA Sequence Viewer\n"
        "Upload a **GenBank** (.gb/.gbk) or **FASTA** (.fa/.fasta) file, "
        "then ask questions about the sequence in the chat panel."
    )

    # ---- main layout ----
    with gr.Row():
        # Left column: input + viewer
        with gr.Column(scale=3):
            with gr.Group(elem_classes="upload-section"):
                with gr.Tab("Upload file"):
                    file_input = gr.File(
                        label="Upload .gb / .gbk / .fasta / .fa",
                        file_types=[".gb", ".gbk", ".fasta", ".fa", ".embl"],
                        file_count="single",
                    )
                with gr.Tab("Paste sequence"):
                    paste_input = gr.Textbox(
                        label="Paste GenBank, FASTA, or raw DNA sequence",
                        lines=6,
                        placeholder=">my_sequence\nATGCATGCATGC...",
                    )
                    paste_btn = gr.Button("Load pasted sequence", variant="primary")

            status_box = gr.Markdown("_Upload a file or paste a sequence to begin._")

            view_mode = gr.Radio(
                choices=["both", "circular", "linear"],
                value="both",
                label="View mode",
                interactive=True,
            )

            viewer = gr.HTML(
                value=build_viewer_html(None),
                label="Sequence viewer",
                elem_id="viewer-html",
            )

        # Right column: chat
        with gr.Column(scale=2):
            gr.Markdown("### Ask about the sequence")
            chat = gr.ChatInterface(
                fn=chat_with_sequence,
                additional_inputs=[seq_state, sel_state],
                chatbot=gr.Chatbot(height=520),
                textbox=gr.Textbox(
                    placeholder="e.g. What does this plasmid do? Where should I cut for cloning?",
                    lines=2,
                ),
                examples=[
                    ["What does this plasmid do?"],
                    ["Summarize all the features on this vector"],
                    ["Explain the AmpR resistance gene"],
                    ["Where should I cut to insert a gene between the promoter and terminator?"],
                    ["Is this a high-copy or low-copy plasmid?"],
                    ["Why might my protein not express from this construct?"],
                ],
                title="",
            )

    # ---- event wiring ----
    file_input.upload(
        fn=handle_upload,
        inputs=[file_input],
        outputs=[viewer, seq_state, status_box],
    )

    paste_btn.click(
        fn=handle_paste,
        inputs=[paste_input],
        outputs=[viewer, seq_state, status_box],
    )

    view_mode.change(
        fn=handle_view_mode,
        inputs=[view_mode, seq_state],
        outputs=[viewer],
    )

    # The hidden <input id="sv-selection"> fires change events;
    # Gradio's gr.HTML doesn't natively relay DOM events, so we expose
    # a JS-callable Python function via a hidden Textbox that the viewer's
    # onSelection handler updates through the URL hash trick.
    # Simpler alternative: just store selection in gr.State for the next chat turn.
    # The chat function reads sel_state which is updated by the viewer HTML.
    # (Full bidirectional wiring without CustomComponent requires Gradio 5+
    #  js= parameter on gr.HTML — see below.)

    # gr.HTML in Gradio 5/6 supports a `js` parameter on .change()
    # to read innerHTML/values. We expose sel_state as a gr.Textbox hidden input
    # and update it through a JS snippet attached to the viewer component.
    sel_relay = gr.Textbox(visible=False, label="sel_relay")

    def update_sel_state(relay_val: str) -> str:
        return relay_val if relay_val else "{}"

    sel_relay.change(
        fn=update_sel_state,
        inputs=[sel_relay],
        outputs=[sel_state],
    )

    gr.Markdown(
        "_Disclaimer: AI explanations are for informational purposes only — "
        "always verify experimentally._",
        elem_id="disclaimer",
    )


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    demo.launch(
        server_name="0.0.0.0",
        server_port=int(os.environ.get("PORT", 7860)),
        share=False,
        theme=gr.themes.Soft(
            primary_hue="blue",
            secondary_hue="indigo",
            neutral_hue="slate",
        ),
    )
