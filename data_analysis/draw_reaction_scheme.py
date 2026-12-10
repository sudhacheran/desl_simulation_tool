"""Draw the reactions coded in utils/desl_lignin_pathways.py as a scheme image.

Each reaction is applied to a small model compound with the script's own
apply_acidolysis function, so the drawn products are what the code produces.
The ring-opening reactions add one water. Route weights, fractions and the
model compounds are illustrative (see the module docstring of desl_lignin_pathways.py).

Sample command:
python data_analysis/draw_reaction_scheme.py --out image/reaction_scheme.png
"""

import argparse
import io
import re
import sys
from pathlib import Path

import matplotlib.image as mpimg
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrow, Rectangle
from PIL import Image

plt.rcParams["pdf.fonttype"] = 42  # embed TrueType fonts so PDF text stays editable
from rdkit import Chem, RDLogger
from rdkit.Chem import Draw, rdChemReactions, rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "utils"))
from desl_lignin_pathways import apply_acidolysis  # noqa: E402

RDLogger.DisableLog("rdApp.*")

# (title, model-compound SMILES, apply_acidolysis keyword arguments, uses water)
REACTIONS = [
    (
        "1. Acyclic α-O-4 hydrolysis (assumed, + H2O)",
        "c1ccc(COc2ccccc2)cc1",
        {"cleavage_fraction": 0.0, "acyclic_alpha_o4_cleavage_fraction": 1.0},
        True,
    ),
    (
        "2. DBDO-like ring opening (assumed, + H2O)",
        "CCCc1cc(OC)c2c(c1)-c1cc(CCC)cc(OC)c1OC(CO)C(c1ccc(O)c(OC)c1)O2",
        {"cleavage_fraction": 0.0, "dbdo_cleavage_fraction": 1.0},
        True,
    ),
    (
        "3. Phenylcoumaran ring opening (assumed, + H2O)",
        "COc1cc(C2Oc3c(OC)cc(CCCO)cc3C2CO)ccc1O",
        {"cleavage_fraction": 0.0, "alpha_o4_cleavage_fraction": 1.0},
        True,
    ),
    (
        "4. β-O-4 cleavage, Hibbert route",
        "COc1cc(C(O)C(CO)Oc2ccccc2OC)ccc1O",
        {"cleavage_fraction": 1.0, "route_weights": (1, 0, 0)},
        False,
    ),
    (
        "5. β-O-4 cleavage, C2-aldehyde route (formaldehyde loss)",
        "COc1cc(C(O)C(CO)Oc2ccccc2OC)ccc1O",
        {"cleavage_fraction": 1.0, "route_weights": (0, 1, 0)},
        False,
    ),
    (
        "6. β-O-4 cleavage, vanillin-type route (very low frequency)",
        "COc1cc(C(O)C(CO)Oc2ccccc2OC)ccc1O",
        {"cleavage_fraction": 1.0, "route_weights": (0, 0, 1)},
        False,
    ),
    (
        "7. β-O-4 without γ-CH2OH (applied only to a model compound, larger lignin dataset do not include this scenario)",
        "C1=CC=C(C=C1)C(COC2=CC=CC=C2)O",
        {"cleavage_fraction": 1.0},
        False,
    ),
]


# Names of the model compounds above, in the same order (descriptive where the
# compound has no common name)
MODEL_COMPOUND_NAMES = [
    "Benzyl phenyl ether",
    "DBDO (5-5 / \u03b2-O-4 / \u03b1-O-4) model with propyl side chains, guaiacyl at C\u03b1",
    "Phenylcoumaran (\u03b2-5) model: dihydrodehydrodiconiferyl-alcohol type",
    "Guaiacylglycerol-\u03b2-guaiacyl ether (GBG, \u03b2-O-4 model)",
    "Guaiacylglycerol-\u03b2-guaiacyl ether (GBG, \u03b2-O-4 model)",
    "Guaiacylglycerol-\u03b2-guaiacyl ether (GBG, \u03b2-O-4 model)",
    "2-Phenoxy-1-phenylethanol (\u03b2-O-4 model without \u03b3-CH2OH)",
]


def reaction_label(index):
    """Return 'title' plus the model-compound name for the reaction at index."""
    return f"{REACTIONS[index][0]}\nModel compound: {MODEL_COMPOUND_NAMES[index]}"


# Structures are drawn at SCALE times their nominal pixel size, with bond widths and
# fonts scaled to match, so they stay sharp when the figures are printed at 600 dpi.
SCALE = 5


def draw_options(scale=SCALE, legend_font_size=16):
    """Return RDKit drawing options with line widths and fonts multiplied by scale."""
    options = Draw.MolDrawOptions()
    options.bondLineWidth *= scale
    options.maxFontSize *= scale
    options.minFontSize *= scale
    options.legendFontSize = legend_font_size * scale
    return options


def save_figure(figure, path):
    """Save figure as a 600 dpi PNG and a vector PDF (same name, .pdf) for print."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    for suffix in (".png", ".pdf"):
        figure.savefig(path.with_suffix(suffix), dpi=600, bbox_inches="tight")


def reaction_image(reactant, uses_water, kwargs, scale=SCALE):
    """Return a PIL image of reactant (+ water) -> products from the script."""
    products = apply_acidolysis(reactant, **kwargs)[0][0]
    if tuple(products) == (Chem.CanonSmiles(reactant),):
        raise RuntimeError(f"No reaction occurred for {reactant}")
    left = reactant + (".O" if uses_water else "")
    right = ".".join(products)
    reaction = rdChemReactions.ReactionFromSmarts(f"{left}>>{right}", useSmiles=True)
    return Draw.ReactionToImage(reaction, subImgSize=(300 * scale, 260 * scale),
                                drawOptions=draw_options(scale, legend_font_size=18))


def build_figure():
    """Return a matplotlib figure with one row per coded reaction."""
    figure, axes = plt.subplots(len(REACTIONS), 1, figsize=(14, 3.5 * len(REACTIONS)))
    for index, (axis, (title, reactant, kwargs, uses_water)) in enumerate(zip(axes, REACTIONS)):
        image = reaction_image(reactant, uses_water, kwargs)
        buffer = io.BytesIO()
        image.save(buffer, format="PNG")
        buffer.seek(0)
        axis.imshow(mpimg.imread(buffer))
        axis.set_title(reaction_label(index), loc="left", fontsize=12, fontweight="bold")
        axis.axis("off")
    figure.suptitle(
        "Reactions coded in desl_lignin_pathways.py (model compounds)",
        fontsize=12,
    )
    figure.tight_layout(rect=[0, 0, 1, 0.98])
    return figure


HIGHLIGHT_BLUE = (0.45, 0.62, 1.0)


def molecule_image(smiles, bond_length=25, scale=SCALE, highlight_atoms=(), labels=None,
                   explicit_methyl=True, trim=False, black_and_white=False, font_size=None):
    """Draw a molecule (SMILES string or RDKit Mol) on a canvas sized to fit it.

    Every molecule drawn with the same bond_length has the same scale, so sizes
    are comparable across images. Methyl groups are labelled CH3 unless
    explicit_methyl is False. Atoms in highlight_atoms are marked with blue circles.
    labels maps SMILES atom-map numbers to text, e.g. '[*:1]' with {1: 'Lignin'}
    or {2: 'R<sup>1</sup>'}; an unlabelled '*' is drawn as a wavy bond (the chain
    continues). trim=True crops the image to the drawing plus a small border.
    black_and_white=True draws all atoms and bonds in black. font_size (in bond
    lengths, e.g. 0.45) gives every atom label the same size, whatever the molecule size.
    """
    mol = Chem.MolFromSmiles(smiles) if isinstance(smiles, str) else Chem.Mol(smiles)
    for atom in mol.GetAtoms():
        if labels and atom.GetAtomMapNum() in labels:
            atom.SetProp("atomLabel", labels[atom.GetAtomMapNum()])
            atom.SetAtomMapNum(0)
    rdDepictor.Compute2DCoords(mol)
    coords = mol.GetConformer().GetPositions()[:, :2]
    pixels_per_unit = bond_length * scale / 1.5  # RDKit depictions use a 1.5 bond length
    longest_label = max([len(re.sub(r"<[^>]+>", "", text)) for text in (labels or {}).values()] + [3])
    margin = (0.55 * longest_label) * bond_length * scale  # room for atom labels such as CH3, OH, Lignin
    width, height = (coords.max(axis=0) - coords.min(axis=0)) * pixels_per_unit + 2 * margin
    drawer = rdMolDraw2D.MolDraw2DCairo(int(width), int(height))
    options = drawer.drawOptions()
    options.fixedBondLength = bond_length * scale
    options.bondLineWidth = scale  # thin lines, as in publication structure drawings
    options.maxFontSize *= scale
    options.minFontSize *= scale
    options.explicitMethyl = explicit_methyl
    if black_and_white:
        options.useBWAtomPalette()
    if font_size is not None:
        options.fixedFontSize = int(font_size * bond_length * scale)
    options.dummiesAreAttachments = True  # unlabelled '*' drawn as a wavy bond
    options.highlightRadius = 0.45  # in bond lengths; large enough to see in print
    highlight_atoms = list(highlight_atoms)
    drawer.DrawMolecule(mol, highlightAtoms=highlight_atoms, highlightBonds=[],
                        highlightAtomColors={index: HIGHLIGHT_BLUE for index in highlight_atoms})
    drawer.FinishDrawing()
    image = Image.open(io.BytesIO(drawer.GetDrawingText())).convert("RGB")
    if trim:
        ink = np.asarray(image).min(axis=2) < 250
        rows, cols = np.flatnonzero(ink.any(axis=1)), np.flatnonzero(ink.any(axis=0))
        border = int(0.3 * bond_length * scale)
        image = image.crop((max(cols[0] - border, 0), max(rows[0] - border, 0),
                            min(cols[-1] + border, image.size[0]), min(rows[-1] + border, image.size[1])))
    return image


def cut_bonds(mol, atom_pairs):
    """Break the bonds between each (atom, atom) pair and return the pieces.

    The atoms at each cut keep their hydrogens, so they show as open valences.
    Returns a list of (piece, cut_atom_indices) in the order RDKit finds the
    pieces (by lowest original atom index).
    """
    editable = Chem.RWMol(mol)
    for pair in atom_pairs:
        for index in pair:
            atom = editable.GetAtomWithIdx(index)
            atom.SetNumExplicitHs(atom.GetTotalNumHs())
            atom.SetNoImplicit(True)
            atom.SetIntProp("cut", 1)
        editable.RemoveBond(*pair)
    broken = editable.GetMol()
    Chem.SanitizeMol(broken)
    return [(piece, [atom.GetIdx() for atom in piece.GetAtoms() if atom.HasProp("cut")])
            for piece in Chem.GetMolFrags(broken, asMols=True)]


def _pack_rows(images, max_width, gap):
    """Place images left to right in rows no wider than max_width.

    Returns (x, y) top-left positions and the total height.
    """
    positions, x, y, row_height = [], 0, 0, 0
    for image in images:
        width, height = image.size
        if x > 0 and x + width > max_width:
            x, y, row_height = 0, y + row_height + gap, 0
        positions.append((x, y))
        x += width + gap
        row_height = max(row_height, height)
    return positions, y + row_height


def _largest_empty_box(ink, cell):
    """Return (x0, y0, x1, y1) of the largest blank, roughly text-shaped area of ink.

    ink is a boolean array (True = drawn pixel). The array is divided into
    cell x cell blocks; a block is blocked if it, or a neighbour, has ink, which
    keeps a margin around the structures. Areas are scored as width x
    min(height, width / 3), so wide areas that suit a line of text win over
    tall narrow ones.
    """
    rows, cols = ink.shape[0] // cell, ink.shape[1] // cell
    blocked = ink[:rows * cell, :cols * cell].reshape(rows, cell, cols, cell).any(axis=(1, 3))
    grown = blocked.copy()
    grown[1:] |= blocked[:-1]
    grown[:-1] |= blocked[1:]
    grown[:, 1:] |= blocked[:, :-1]
    grown[:, :-1] |= blocked[:, 1:]
    best_score, best_box = -1, (0, 0, cols, rows)
    heights = np.zeros(cols, dtype=int)
    for row in range(rows):
        heights = np.where(grown[row], 0, heights + 1)
        stack = []  # (start column, height): largest rectangle under a histogram
        for col in range(cols + 1):
            height = heights[col] if col < cols else 0
            start = col
            while stack and stack[-1][1] >= height:
                start, top_height = stack.pop()
                width = col - start
                score = width * min(top_height, width / 3)
                if top_height and score > best_score:
                    best_score, best_box = score, (start, row - top_height + 1, col, row + 1)
            stack.append((start, height))
    x0, y0, x1, y1 = best_box
    return x0 * cell, y0 * cell, x1 * cell, y1 * cell


def mwl_fragment_figure(mwl_smiles, fragments, mwl_title="MWL structure",
                        fragment_title="Lignin fragments\nafter DES treatment",
                        width_inches=12, font="Arial", fontsize=26):
    """Return a figure with the MWL structure on top and its DES fragments below.

    All structures share one bond length, so fragment sizes compare directly to
    the parent. Fragments are drawn largest first and packed left to right into
    rows; each product is drawn once per occurrence, as in the fragment list.
    Each heading is centred in the largest blank area of its own section.
    """
    scale = SCALE
    gap = 15 * scale
    mwl = molecule_image(mwl_smiles)
    by_size = sorted(fragments, key=lambda s: Chem.MolFromSmiles(s).GetNumHeavyAtoms(), reverse=True)
    pieces = [molecule_image(s) for s in by_size]
    canvas_width = max(mwl.size[0], max(p.size[0] for p in pieces))
    positions, pieces_height = _pack_rows(pieces, canvas_width, gap)

    separator_y = mwl.size[1] + gap
    fragments_top = separator_y + gap
    canvas_height = fragments_top + pieces_height

    canvas = Image.new("RGB", (canvas_width, canvas_height), "white")
    canvas.paste(mwl.convert("RGB"), ((canvas_width - mwl.size[0]) // 2, 0))
    for piece, (x, y) in zip(pieces, positions):
        canvas.paste(piece.convert("RGB"), (x, fragments_top + y))
    pixels = np.asarray(canvas)

    figure = plt.figure(figsize=(width_inches, width_inches * canvas_height / canvas_width))
    axis = figure.add_axes([0, 0, 1, 1])
    axis.imshow(pixels, extent=(0, canvas_width, canvas_height, 0))
    axis.set_xlim(0, canvas_width)
    axis.set_ylim(canvas_height, 0)
    axis.axis("off")
    axis.plot([0, canvas_width], [separator_y, separator_y], color="black", lw=0.6)

    ink = pixels.min(axis=2) < 240
    for title, top, bottom in [(mwl_title, 0, separator_y), (fragment_title, fragments_top, canvas_height)]:
        x0, y0, x1, y1 = _largest_empty_box(ink[top:bottom], cell=8 * scale)
        axis.text((x0 + x1) / 2, top + (y0 + y1) / 2, title, color="black", fontsize=fontsize,
                  family=font, ha="center", va="center")
    return figure


ARROW = "->"  # placeholder in an image list: draw a reaction arrow here


def workflow_figure(top, steps, bottom, width_inches=8, font="Arial", fontsize=9, fontweight="bold"):
    """Return a workflow figure: start structure, one box per step, final structures.

    top and bottom are dicts with 'label', 'images' (PIL images) and 'stats'
    (text shown on the right); each step is a dict with 'label' and 'images',
    where an image entry may be ARROW. All images are shown at one common scale,
    so structures keep the same bond length throughout the figure.
    """
    width = 1000                                  # layout units across the figure
    units_per_point = width / (width_inches * 72)
    gap_px, arrow_px = 8 * SCALE, 50 * SCALE      # spacing in image pixels
    side_x = (250, 700)                           # image area of the top and bottom rows
    box_x0, box_x1, pad, step_label_width = 60, 985, 12, 190
    step_x = (box_x0 + pad + step_label_width, box_x1 - 2 * pad)

    def natural_width(images):
        return sum(arrow_px if i is ARROW else i.size[0] for i in images) + gap_px * (len(images) - 1)

    def natural_height(images):
        return max(i.size[1] for i in images if i is not ARROW)

    def text_height(text):
        return (text.count("\n") + 1) * fontsize * 1.3 * units_per_point

    rows = [(top["images"], side_x), (bottom["images"], side_x)] + [(s["images"], step_x) for s in steps]
    scale = min((x1 - x0) / natural_width(images) for images, (x0, x1) in rows)

    # vertical layout (units, downwards)
    y = 10
    top_height = max(natural_height(top["images"]) * scale, text_height(top["stats"]))
    top_y, y = y, y + top_height
    arrow1, y = (y + 8, y + 48), y + 56
    y += pad
    step_rows = []
    for step in steps:
        height = max(natural_height(step["images"]) * scale, text_height(step["label"])) + 2 * pad
        step_rows.append((y, height))
        y += height + pad
    arrow2, y = (y + 8, y + 48), y + 56
    bottom_height = max(natural_height(bottom["images"]) * scale, text_height(bottom["stats"]))
    bottom_y, height = y, y + bottom_height + 10

    figure = plt.figure(figsize=(width_inches, width_inches * height / width))
    axis = figure.add_axes([0, 0, 1, 1])
    text = dict(fontsize=fontsize, family=font, fontweight=fontweight, color="black", va="center")

    def draw_row(images, x0, x1, row_top, row_height):
        x = x0 + (x1 - x0 - natural_width(images) * scale) / 2
        middle = row_top + row_height / 2
        for image in images:
            if image is ARROW:
                w = arrow_px * scale
                axis.annotate("", xy=(x + 0.85 * w, middle), xytext=(x + 0.15 * w, middle),
                              arrowprops=dict(arrowstyle="-|>", color="black", lw=1, mutation_scale=12))
            else:
                w, h = image.size[0] * scale, image.size[1] * scale
                axis.imshow(np.asarray(image), extent=(x, x + w, middle + h / 2, middle - h / 2))
            x += w + gap_px * scale

    def down_arrow(y0, y1):
        axis.add_patch(FancyArrow(sum(side_x) / 2, y0, 0, y1 - y0, width=10, head_width=28, head_length=16,
                                  length_includes_head=True, facecolor="white", edgecolor="gray", lw=0.8))

    for row, row_top, row_height in [(top, top_y, top_height), (bottom, bottom_y, bottom_height)]:
        draw_row(row["images"], *side_x, row_top, row_height)
        axis.text(side_x[0] / 2, row_top + row_height / 2, row["label"], ha="center", **text)
        axis.text(side_x[1] + 30, row_top + row_height / 2, row["stats"], ha="left", **text)
    down_arrow(*arrow1)
    down_arrow(*arrow2)
    for step, (row_top, row_height) in zip(steps, step_rows):
        axis.add_patch(Rectangle((box_x0 + pad, row_top), box_x1 - box_x0 - 2 * pad, row_height,
                                 fill=False, edgecolor="gray", lw=0.8))
        axis.text(box_x0 + pad + step_label_width / 2, row_top + row_height / 2, step["label"],
                  ha="center", **text)
        draw_row(step["images"], *step_x, row_top, row_height)

    axis.set_xlim(0, width)
    axis.set_ylim(height, 0)
    axis.axis("off")
    return figure


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--out", default="image/reaction_scheme.png")
    args = parser.parse_args()
    figure = build_figure()
    save_figure(figure, args.out)
    print(f"Saved reaction scheme to {args.out} (600 dpi) and {Path(args.out).with_suffix('.pdf')}")


if __name__ == "__main__":
    main()
