# GView — LLM-Powered DNA Sequence Viewer

An interactive plasmid/vector viewer with an AI chat panel that can explain
annotations, suggest cloning strategies, and answer molecular biology questions.

## Quick start

```bash
pip install -r requirements.txt
export ANTHROPIC_API_KEY=sk-ant-...   # Windows: $env:ANTHROPIC_API_KEY = "sk-ant-..."
python app.py
# → http://localhost:7860
```

## Features

- Upload **GenBank** (.gb / .gbk) or **FASTA** (.fa / .fasta) files
- Interactive circular + linear plasmid map (SeqViz)
- Click a feature in the viewer → it gets highlighted in chat context
- Ask questions → Claude Haiku answers with full feature-table context
- Streaming responses

## Deploy to HuggingFace Spaces

1. Push this repo to HF (or `gradio deploy`)
2. Add `ANTHROPIC_API_KEY` under **Settings → Secrets**
3. Done — free CPU hosting is sufficient

## Fallbacks

See `GView_PROJECT_BRIEF.md` for the full fallback ladder if SeqViz CDN loading
fails (custom esbuild bundle, Streamlit alternative, etc.).
