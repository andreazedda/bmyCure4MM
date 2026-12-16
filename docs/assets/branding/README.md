# bmyCure4MM brand assets

Andrea Zedda approved this BMI-family project logo on 2026-12-16. The historical puzzle geometry is preserved; the detached tile depicts a stylized plasma cell and antibody. The project wordmark is purple. This is branding, not a medical efficacy or regulatory claim.

## Source and derivatives

- `bmyCure4MM_logo.tex`: self-contained LaTeX/TikZ vector master. Compile with `pdflatex` (standalone, TikZ, etoolbox). Set `\\def\\BMIProjectVariant{symbol}` before inputting the file for the symbol-only version.
- `mmportal/static/img/bmycure4mm-brand-full.png`: 512×512 public landing artwork.
- `mmportal/static/img/bmycure4mm-brand-symbol.png`: 192×192 navigation artwork.
- `mmportal/static/img/bmycure4mm-favicon.ico`: 16, 32, 48, 64 pixel icons.

The web derivatives use the approved master renders, tight alpha-bound cropping, proportional resampling and a dark #08090A background. They are served as first-party Django static assets. Preserve the existing adjacent accessible brand name and E1 Research Prototype label; the image is decorative in that context. Do not remove research-only wording, modify access rules or infer therapeutic efficacy from the mark.

Deployment acceptance: pass repository CI, verify logo and favicon on public documentation and authenticated pages, test desktop/mobile navbar, ensure E1 labels and existing navigation remain intact.
