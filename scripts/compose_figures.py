"""Combine the English R panels into five manuscript figures."""

import argparse
import os
import shutil
import subprocess
from io import BytesIO
from pathlib import Path

from pypdf import PdfReader, PdfWriter, Transformation
from reportlab.pdfgen import canvas


POINTS_PER_CM = 72 / 2.54
WIDTH = 15

# Each panel is (PDF stem, left edge, top edge, render scale).
# Coordinates are measured in centimetres on the final page.
LAYOUTS = [
    (
        "Fig_1_Networks_and_score_distributions", 12.20,
        [("six_networks", 0, .45, 1), ("score_distributions", 8.35, .45, 1)],
        [("A", .10, .04), ("B", 8.45, .04)],
    ),
    (
        "Fig_2_ACC_and_PFC_communication_profiles", 12.35,
        [("regional_difference_chords", .04, .45, 1),
         ("regional_cell_type_differences", 7.92, .45, 3),
         ("acc_pfc_score_scatter", .04, 7.14, 3),
         ("regional_gap_distribution", 7.92, 7.14, 3)],
        [("A", .10, .04), ("B", 8.02, .04), ("C", .10, 6.72), ("D", 8.02, 6.72)],
    ),
    (
        "Fig_3_Group_differences_in_communication", 16.15,
        [("total_scores", .04, .45, 3), ("cell_type_score_changes", 6.36, .45, 3),
         ("acc_pfc_difference_heatmaps", .04, 7.30, 3),
         ("candidate_edges_lollipop", 8.87, 7.30, 3)],
        [("A", .10, .04), ("B", 6.46, .04), ("C", .10, 6.88), ("D", 8.97, 6.88)],
    ),
    (
        "Fig_4_SFARI_annotations_and_cascade_networks", 21.75,
        [("sfari_node_distribution", 0, .45, 3), ("ACC_four_layer_network", 0, 5.10, 3),
         ("PFC_four_layer_network", 0, 13.40, 3)],
        [("A", .10, .04), ("B", .10, 4.68)],
    ),
    (
        "Fig_5_Comparison_of_seven_methods", 16.10,
        [("ACC_top50_upset", .04, .46, 1), ("PFC_top50_upset", .04, 3.93, 1),
         ("target_cell_type_localization", 6.4, .50, 1),
         ("score_directions_and_experimental_agreement", 0, 7.69, 3)],
        [("A", .10, .04), ("B", 6.50, .04), ("C", .10, 7.25), ("D", 9.95, 7.25)],
    ),
]


def rasterize(pdf, executable, dpi):
    subprocess.run([executable, "-singlefile", "-png", "-r", str(dpi),
                    str(pdf), str(pdf.with_suffix(""))], check=True)


def label_layer(height, labels):
    buffer = BytesIO()
    overlay = canvas.Canvas(buffer, pagesize=(WIDTH * POINTS_PER_CM, height * POINTS_PER_CM))
    overlay.setFont("Helvetica-Bold", 9)
    for letter, left, top in labels:
        overlay.drawString(left * POINTS_PER_CM, (height - top) * POINTS_PER_CM - 9, letter)
    overlay.save()
    buffer.seek(0)
    return PdfReader(buffer).pages[0]


def compose(source, destination, number, executable, dpi):
    stem, height, panels, labels = LAYOUTS[number - 1]
    output = destination / f"Result_{number}"
    output.mkdir(parents=True, exist_ok=True)
    writer = PdfWriter()
    page = writer.add_blank_page(WIDTH * POINTS_PER_CM, height * POINTS_PER_CM)
    for panel, left, top, scale in panels:
        input_pdf = source / f"result{number}" / "figures" / f"{panel}.pdf"
        panel_page, = PdfReader(input_pdf).pages
        width = float(panel_page.mediabox.width) / (scale * POINTS_PER_CM)
        panel_height = float(panel_page.mediabox.height) / (scale * POINTS_PER_CM)
        # Cairo rounds some PDF dimensions to whole points.
        if left + width > WIDTH + .05 or top + panel_height > height + .05:
            raise ValueError(f"Panel {panel} exceeds the canvas: {width:.3f} × {panel_height:.3f} cm")
        shift = Transformation().scale(1 / scale).translate(
            left * POINTS_PER_CM, (height - top - panel_height) * POINTS_PER_CM
        )
        page.merge_transformed_page(panel_page, shift)

        panel_dir = output / "panels"
        panel_dir.mkdir(exist_ok=True)
        normalized = PdfWriter()
        normalized_page = normalized.add_blank_page(width * POINTS_PER_CM, panel_height * POINTS_PER_CM)
        normalized_page.merge_transformed_page(panel_page, Transformation().scale(1 / scale))
        panel_pdf = panel_dir / f"{panel}.pdf"
        normalized.write(panel_pdf)
        rasterize(panel_pdf, executable, dpi)

    page.merge_page(label_layer(height, labels))
    composite = output / f"{stem}.pdf"
    writer.write(composite)
    rasterize(composite, executable, dpi)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="Root of the R output (result1 to result5).")
    parser.add_argument("--output", type=Path, required=True, help="Separate figure export directory.")
    parser.add_argument("--pdftoppm", default=os.getenv("PDFTOPPM") or shutil.which("pdftoppm"))
    parser.add_argument("--dpi", type=int, default=450)
    args = parser.parse_args()
    if not args.pdftoppm:
        parser.error("Specify the Poppler pdftoppm executable with --pdftoppm.")
    if args.input.resolve() == args.output.resolve():
        parser.error("Use a separate directory for composite figures.")
    for number in range(1, 6):
        compose(args.input, args.output, number, args.pdftoppm, args.dpi)


if __name__ == "__main__":
    main()
