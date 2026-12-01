"""Build the second version of the El Nino deck from the first one.

The first deck is the template: its master, layouts, fonts and the eight
slides of narrative that open it are kept exactly as they are. This script
only does what the brief asked for.

  * removes the standalone 2025 PfPR map, because the four-panel map later
    in the deck carries both years
  * swaps every forecast figure for one whose scale has an explicit zero
    break and numeric class labels in place of "Much drier" to "Much wetter"
  * adds the median of the forecast window beside its peak month
  * adds the month-by-month view, the peak-against-median comparison, and
    the WHO subregion ranking
  * adds the El Nino history, net use and funding slides
  * drops everything after the population section of the first deck

Run R/18 to R/21 first: this script places the figures they write and
reads the tables they write for the numbers quoted in the text.

    python scripts/build_deck_v2.py
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

from PIL import Image
from pptx import Presentation
from pptx.enum.shapes import MSO_SHAPE_TYPE
from pptx.util import Inches, Pt

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "presentation" / "Impact of El Nino on High Malaria Risk.pptx"
OUT = ROOT / "presentation" / "Impact of El Nino on High Malaria Risk v2.pptx"
FIG = ROOT / "outputs" / "enso_burden" / "figures" / "deck_v2"
TAB = ROOT / "outputs" / "enso_burden" / "tables"

BODY_FONT = "Source Sans Pro"
BODY_SIZE = 16
SMALL_SIZE = 14

# the box a full-width figure is fitted into, in inches on a 10 x 5.625 slide
FULL_BOX = (0.22, 0.72, 9.56, 4.78)

SLD_ID = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"


# ---------------------------------------------------------------------------
# slide list surgery
# ---------------------------------------------------------------------------

def sld_list(prs):
    return prs.slides._sldIdLst


def delete_slides(prs, indexes):
    """Remove slides by 0-based index, dropping their relationship too."""
    lst = sld_list(prs)
    items = list(lst)
    for i in sorted(indexes, reverse=True):
        el = items[i]
        prs.part.drop_rel(el.get(SLD_ID))
        lst.remove(el)


def move_slide(prs, old_index, new_index):
    lst = sld_list(prs)
    items = list(lst)
    el = items[old_index]
    lst.remove(el)
    lst.insert(new_index, el)


def layout(prs, name):
    for master in prs.slide_masters:
        for lay in master.slide_layouts:
            if lay.name == name:
                return lay
    raise KeyError(f"no layout named {name!r}")


def add_slide_at(prs, layout_name, position):
    """Append a slide from a layout, then move it to a 0-based position."""
    slide = prs.slides.add_slide(layout(prs, layout_name))
    move_slide(prs, len(sld_list(prs)) - 1, position)
    return slide


# ---------------------------------------------------------------------------
# shape helpers
# ---------------------------------------------------------------------------

def remove_pictures(slide):
    for shape in list(slide.shapes):
        if shape.shape_type == MSO_SHAPE_TYPE.PICTURE:
            shape._element.getparent().remove(shape._element)


def remove_body_placeholders(slide):
    """Drop every placeholder that is not the title."""
    for shape in list(slide.shapes):
        if not shape.is_placeholder:
            continue
        if shape.placeholder_format.idx != 0:
            shape._element.getparent().remove(shape._element)


def fit_picture(slide, path, box=FULL_BOX):
    """Place an image inside a box, keeping its aspect and centring it."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(path)
    img_w, img_h = Image.open(path).size
    left, top, width, height = box
    scale = min(width / img_w, height / img_h)
    w, h = img_w * scale, img_h * scale
    return slide.shapes.add_picture(
        str(path),
        Inches(left + (width - w) / 2),
        Inches(top + (height - h) / 2),
        Inches(w),
        Inches(h),
    )


def title_shape(slide):
    if slide.shapes.title is not None:
        return slide.shapes.title
    for shape in slide.shapes:
        if shape.is_placeholder and shape.placeholder_format.idx == 0:
            return shape
    return None


def set_title(slide, text):
    shape = title_shape(slide)
    if shape is None:
        raise ValueError("slide has no title placeholder")
    shape.text_frame.text = text


def body_shape(slide):
    for shape in slide.shapes:
        if not shape.has_text_frame:
            continue
        if shape.is_placeholder and shape.placeholder_format.idx != 0:
            return shape
    return None


def set_body(slide, paragraphs, size=BODY_SIZE):
    """Write paragraphs into the content placeholder, matching the deck's
    run formatting: explicit point size, Source Sans Pro, 8pt before each
    paragraph after the first."""
    shape = body_shape(slide)
    if shape is None:
        raise ValueError("slide has no body placeholder")
    tf = shape.text_frame
    tf.clear()
    for i, text in enumerate(paragraphs):
        para = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        if i > 0:
            para.space_before = Pt(8)
        run = para.add_run()
        run.text = text
        run.font.size = Pt(size)
        run.font.name = BODY_FONT
    return shape


def set_notes(slide, text):
    slide.notes_slide.notes_text_frame.text = text


def picture_slide(slide, title, figure, box=FULL_BOX, notes=None):
    remove_pictures(slide)
    remove_body_placeholders(slide)
    set_title(slide, title)
    fit_picture(slide, FIG / figure, box)
    if notes:
        set_notes(slide, notes)


# ---------------------------------------------------------------------------
# numbers read back from the pipeline
# ---------------------------------------------------------------------------

def read_csv(name):
    path = TAB / name
    if not path.exists():
        return None
    with path.open(newline="", encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


def num(value, default=None):
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def signed(value, digits=2, unit=""):
    return f"{value:+.{digits}f}{unit}"


def history_paragraphs():
    """The El Nino history slide, written from the tables R/20 wrote so the
    numbers on the slide and the numbers in the figure cannot drift.

    Returns (paragraphs, notes). The slide keeps five paragraphs; anything
    else that is worth saying goes to the speaker notes, because the body
    placeholder does not shrink text and will simply run off the slide."""
    effect = read_csv("enso_effect_v2.csv")
    seasons = read_csv("enso_seasons_v2.csv")
    surveys = read_csv("survey_pfpr_year_v2.csv")
    region = read_csv("enso_effect_region_v2.csv")
    pred = {r["series"]: r for r in (read_csv("enso_prediction_v2.csv") or [])}

    if not effect or not seasons:
        return (
            [
                "Run R/20_enso_history.R to fill this slide: it writes the "
                "numbers quoted here."
            ],
            "",
        )

    events = [r for r in seasons if r["is_enso"] == "TRUE"]
    past = [r for r in events if int(r["season"]) < 2026]
    strong = [r for r in past if r["strength"] == "Very strong"]
    coming = events[-1]

    by_series = {r["series"]: r for r in effect}
    pf = by_series.get("Modelled PfPR 2-10 (pp/yr)")
    itn = by_series.get("Modelled net use (pp/yr)")
    pred_pf = pred.get("Modelled PfPR 2-10 (pp/yr)")
    pred_itn = pred.get("Modelled net use (pp/yr)")

    first = min(int(r["year"]) for r in surveys) if surveys else 1993
    paras, notes = [], []

    paras.append(
        f"Since {first} there have been {len(past)} El Nino seasons on the "
        f"CPC index, {len(strong)} of them very strong ("
        + ", ".join(r["label"] for r in strong)
        + f"). At a mean index of {num(coming['roni_mean']):.1f}, the "
        "forecast 2026-27 season would be the strongest of them."
    )

    if pf:
        paras.append(
            "Prevalence has no clear El Nino signature across the continent. "
            f"In the year after an El Nino season, population-weighted PfPR "
            f"2-10 changes by {signed(num(pf['mean_enso']), 2)} points "
            f"against {signed(num(pf['mean_other']), 2)} in every other "
            f"year: a difference of {signed(num(pf['effect']), 2)} "
            f"({signed(num(pf['lower']), 2)} to "
            f"{signed(num(pf['upper']), 2)}, {num(pf['n_enso']):.0f} El Nino "
            f"years against {num(pf['n_other']):.0f})."
        )

    if pred_pf:
        years = [y.strip() for y in pred_pf["path_years"].split(",")]
        path = " and ".join([", ".join(years[:-1]), years[-1]]) if len(years) > 1 else years[0]
        paras.append(
            f"Carried forward through {path}, the predicted "
            f"{pred_pf['target_year']} figure is "
            f"{num(pred_pf['value']):.1f}% against "
            f"{num(pred_pf['base_value']):.1f}% in {pred_pf['base_year']}: "
            f"{signed(num(pred_pf['path_change']), 1)} points over the two "
            f"years, 80% prediction interval "
            f"{signed(num(pred_pf['path_lower']), 1)} to "
            f"{signed(num(pred_pf['path_upper']), 1)}, of which the El Nino "
            f"year itself is {signed(num(pred_pf['change']), 1)} "
            f"({signed(num(pred_pf['change_lower']), 1)} to "
            f"{signed(num(pred_pf['change_upper']), 1)}). That is the range "
            "to quote, and it is a continental average, not a figure for the "
            "districts this forecast singles out."
        )

    if itn and pred_itn:
        lo, hi = num(pred_itn["change_lower"]), num(pred_itn["change_upper"])
        verdict = (
            "so on this evidence it falls"
            if hi < 0
            else "so on this evidence it holds or rises"
            if lo > 0
            else "an interval that spans zero, so this evidence does not "
            "settle the direction"
        )
        slower = num(itn["effect"]) < 0
        paras.append(
            "Net use has risen in El Nino years, not dropped, but "
            + ("by less than in other years: " if slower else "by more: ")
            + f"{signed(num(itn['mean_enso']), 2)} points against "
            f"{signed(num(itn['mean_other']), 2)} "
            f"(p = {num(itn['p_value']):.2f}). Our prediction for "
            f"{pred_itn['target_year']} is {num(pred_itn['value']):.1f}% "
            f"({num(pred_itn['value_lower']):.1f} to "
            f"{num(pred_itn['value_upper']):.1f}); in the El Nino year itself "
            f"{signed(num(pred_itn['change']), 1)} points ({signed(lo, 1)} to "
            f"{signed(hi, 1)}), {verdict}."
        )

    paras.append(
        "Net use follows mass campaigns and campaigns follow grant cycles, "
        "not the weather, so what moves it next year is on the funding "
        "slide. MAP's modelled surfaces begin in 2000, so the 1997-98 El "
        "Nino is carried by survey points alone, and those points show the "
        "direction of travel rather than a comparable level."
    )

    if region:
        rows = [
            r
            for r in region
            if r["series"] == "Modelled PfPR 2-10 (pp/yr)"
            and r["subregion"] != "All endemic districts"
            and num(r["effect"]) is not None
        ]
        if rows:

            def span(r):
                lo, hi = num(r["lower"]), num(r["upper"])
                if lo is None or hi is None:
                    return ""
                return f" ({signed(lo, 2)} to {signed(hi, 2)})"

            notes.append(
                "By subregion, the El Nino year effect on PfPR is: "
                + "; ".join(
                    f"{r['subregion']} {signed(num(r['effect']), 2)}{span(r)}"
                    for r in sorted(
                        rows, key=lambda r: num(r["effect"], 0), reverse=True
                    )
                )
                + "."
            )

    notes.append(
        "The confidence interval on the continental effect spans zero. It is "
        "an average over districts that mostly get no strong forecast "
        "signal; the forecast-wetter districts are a small, concentrated "
        "subset and the average cannot be read onto them."
    )
    notes.append(
        "Survey sampling effort varies enormously: from about 100 African "
        "points a year in the mid 1990s to over 3,000 in 2021. The survey "
        "line is a country-balanced index, averaging country rates rather "
        "than pooling children, which limits but does not remove that bias."
    )

    # a blank line between notes; written as a literal so the separator is
    # visible rather than hidden in an escape
    return paras, """

""".join(notes)


# ---------------------------------------------------------------------------
# the deck
# ---------------------------------------------------------------------------

def facts_table():
    """The numbers R/19 wrote, as {metric: (value, text)}."""
    rows = read_csv("deck_v2_facts.csv") or []
    return {r["metric"]: (num(r["value"]), r.get("text") or "") for r in rows}


def subregion_at_risk():
    """{(panel, subregion): people in millions} from R/19."""
    out = {}
    for r in read_csv("at_risk_subregion_v2.csv") or []:
        key = (r["panel"], r["subregion"])
        out[key] = out.get(key, 0.0) + (num(r["people_m"]) or 0.0)
    return out


def maps_paragraphs():
    """The interpretation that closes the forecast-map section."""
    f = facts_table()
    shift = (read_csv("risk_bands_shift.csv") or [{}])[0]

    def v(name, default=0.0):
        return (f.get(name) or (default, ""))[0] or default

    paras = []

    if shift:
        paras.append(
            "Weighted by population, parasite prevalence across Africa's "
            "endemic districts is almost unchanged between the two super El "
            f"Nino years ({num(shift['weighted_base']):.2f}% in 2015 against "
            f"{num(shift['weighted_now']):.2f}% in 2025). The movement is in "
            "the bands rather than in the average: "
            f"{num(shift['moved_down']):.0f} districts sit in a lower "
            f"transmission band than they did in 2015, and "
            f"{num(shift['moved_up']):.0f} in a higher one."
        )

    paras.append(
        "The clearest change is the contraction of the high band across the "
        "Sahel, Guinea and Mozambique, which were largely above 35% "
        "prevalence in 2015 and mostly in the 10 to 35% band by 2025."
    )

    if f:
        paras.append(
            "Reading the forecast window by its median rather than by its "
            "peak month changes the picture more than the decade between "
            "the two El Ninos does. The median is smaller than the peak "
            f"month in {v('median_smaller_pct'):.0f}% of districts: the "
            f"count forecast at least {abs(v('wet_z', 0.5))} standard "
            "deviations wetter falls from "
            f"{v('wetter_units_peak'):.0f} districts to "
            f"{v('wetter_units'):.0f}, and the count at least "
            f"{abs(v('dry_z', -0.5))} standard deviations drier from "
            f"{v('drier_units_peak'):.0f} to {v('drier_units'):.0f}. Every "
            "count later in this deck is built on the median."
        )

    paras.append(
        "Both years are weighted by the same population grid, so the "
        "difference between them is transmission changing rather than "
        "people moving."
    )

    return paras



# the subregion names as they read inside a sentence; the table's own
# labels are built for an axis, not for prose
SUBREGION_PROSE = {
    "West Africa": "west Africa",
    "Central Africa": "central Africa",
    "East and southern Africa, high transmission":
        "the high-transmission countries of east and southern Africa",
    "East and southern Africa, low transmission":
        "the low-transmission countries of east and southern Africa",
    "Eastern Mediterranean Region": "the WHO Eastern Mediterranean Region",
}


def population_paragraphs():
    """The interpretation that closes the population section, written from
    the tables rather than typed in, so a change of summary or of threshold
    cannot leave the slide quoting the previous run."""
    f = facts_table()
    sub = subregion_at_risk()

    if not f:
        return [
            "Run R/19_deck_v2_bars.R to fill this slide: it writes the "
            "numbers quoted here."
        ]

    def v(name, default=0.0):
        return (f.get(name) or (default, ""))[0] or default

    def t(name):
        return (f.get(name) or (0.0, ""))[1]

    wet_sub = sorted(
        ((k[1], people) for k, people in sub.items()
         if k[0] == "Forecast wetter" and people > 0.05),
        key=lambda x: -x[1],
    )

    paras = [
        "Most of Africa's endemic population lives where the forecast "
        f"anomaly is close to normal. The rainfall forecast gives a reading "
        f"for {v('rain_reading_people_m'):.0f} million of the "
        f"{v('endemic_people_m') / 1000:.2f} billion people inside the "
        "transmission limits; of those, "
        f"{v('rain_wet_people_m'):.0f} million are where the median "
        "forecast month is at least half a millimetre a day wetter than "
        f"normal and {v('rain_dry_people_m'):.0f} million where it is at "
        "least half a millimetre drier.",
        "Counting only districts already in the moderate and high "
        "transmission bands, and classifying each district by how unusual "
        f"the median of its window is, {v('wetter_people_m'):.0f} million "
        f"people are in the forecast-wetter group and "
        f"{v('drier_people_m'):.0f} million in the forecast-drier group. "
        f"Read by the peak month of the same window those groups are "
        f"{v('wetter_people_peak_m'):.0f} million and "
        f"{v('drier_people_peak_m'):.0f} million: the choice of summary "
        "moves this number more than anything else in the deck.",
    ]

    if wet_sub:
        bits = [
            f"{people:.0f} million in {SUBREGION_PROSE.get(name, name)}"
            for name, people in wet_sub[:2]
        ]
        named = ", and ".join(bits) if len(bits) > 1 else bits[0]
        west_wet = sub.get(("Forecast wetter", "West Africa"), 0.0)
        west_dry = sub.get(("Forecast drier", "West Africa"), 0.0)
        paras.append(
            f"Those {v('wetter_people_m'):.0f} million sit almost entirely "
            f"in two WHO subregions: {named}. West Africa, which carries "
            "the heaviest malaria burden on the continent, holds "
            + (
                "none of the wetter group on this measure"
                if west_wet < 0.05
                else f"{west_wet:.1f} million of the wetter group"
            )
            + f" and {west_dry:.1f} million of the drier one."
        )

    paras.append(
        "Every endemic district is forecast warmer than its own normal. The "
        f"anomaly runs from {v('temp_min'):+.1f} to {v('temp_max'):+.1f} "
        f"degrees and {'no district falls' if v('temp_below_zero_units') == 0 else 'few districts fall'} "
        "below zero, which is why the class under zero on the temperature "
        "panel is drawn and left empty; "
        f"{v('temp_top_people_m'):.0f} million people live in districts "
        f"forecast between {t('temp_top_people_m').replace(' to ', ' and ')} "
        "degrees above normal."
    )

    return paras



INTERP_FUNDING = [
    "The two subregions holding the forecast-wetter population are the two "
    "whose reported malaria funding roughly halved between 2015 and 2024: "
    "central Africa from US$ 451 million to US$ 220 million, and the "
    "high-transmission countries of east and southern Africa from US$ 879 "
    "million to US$ 439 million. Both now report under a dollar a year per "
    "person at risk.",
    "Part of that fall is an accounting gap. US$ 813 million of United "
    "States bilateral funding for 2024 could not be assigned to any country "
    "after the Malaria Operational Plans went unpublished. West Africa's "
    "doubling is distorted the other way, by unusually high reported "
    "domestic figures from the Niger.",
    "What is coming is not an accounting gap. The Global Fund's eighth "
    "replenishment raised US$ 12.64 billion against an US$ 18 billion "
    "target; country allocations for 2026 to 2028 are 17.9% below the last "
    "cycle and the malaria share falls from US$ 4.18 billion to US$ 3.54 "
    "billion. All malaria funding in 2024 was US$ 3.9 billion against a "
    "requirement of US$ 9.3 billion a year.",
    "It is already visible in the nets: modelled net use across these "
    "districts fell 4.7 points in 2024, the largest single-year fall in the "
    "series, in the year after both the 2023-24 El Nino and the suspension "
    "of US global health programming.",
]


def funding_paragraphs():
    """The funding interpretation, closing on the count this deck actually
    reports rather than on a number typed in beside it."""
    f = facts_table()
    wet = (f.get("wetter_people_m") or (0.0, ""))[0] or 0.0
    peak = (f.get("wetter_people_peak_m") or (0.0, ""))[0] or 0.0
    return INTERP_FUNDING + [
        f"So the forecast places {wet:.0f} million people in moderate and "
        "high transmission districts into a season wetter than normal - "
        f"{peak:.0f} million if the window is read by its peak month "
        "rather than its median - in the two subregions with the least "
        "money per person at risk, in the first Global Fund cycle in over a "
        "decade in which that money falls."
    ]

FUNDING_NOTES = (
    "MAP's 2025 net use value repeats 2024 exactly, so it is carried "
    "forward in this release rather than independently estimated.\n\n"
    "The United States is the largest single contributor and is not shown "
    "as a cut: Congress held bilateral malaria at about US$ 805 million for "
    "FY2026 after a request to drop it to US$ 424 million. The disruption "
    "is in delivery, not in the appropriation, which is why the 2024 "
    "country allocations are missing from the subregion totals.\n\n"
    "Sources: World malaria report 2025, Annex 3 and Chapter 4; Global "
    "Fund, Grant Cycle 8 Allocation and Catalytic Investments, 25 March "
    "2026; Global Fund 8th Replenishment; KFF on the President's Malaria "
    "Initiative, FY2026."
)


def ensure_writable(path: Path):
    """Fail early and legibly if the deck is open somewhere.

    PowerPoint holds a write lock on an open file, and python-pptx only
    finds out at the very end, after the whole deck has been rebuilt: the
    traceback it raises then comes from inside zipfile and says nothing
    about PowerPoint. The lock file PowerPoint leaves beside the deck is
    not a reliable signal either - it is absent when the file is opened
    read-only - so the test here is simply whether the file can be opened
    for writing."""
    if not path.exists():
        return
    try:
        with path.open("r+b"):
            pass
    except PermissionError:
        sys.exit(
            f"{path.name} is open in another program and cannot be written.\n"
            "PowerPoint locks a deck while it is open; close it and run this "
            "again."
        )


def build():
    if not SRC.exists():
        sys.exit(f"missing source deck: {SRC}")

    ensure_writable(OUT)

    prs = Presentation(str(SRC))
    n_before = len(prs.slides._sldIdLst)
    print(f"source deck: {n_before} slides")

    # 1. drop the standalone 2025 PfPR map (slide 9) and everything after
    #    the population section (slides 19 to 29), keeping the closing slide
    delete_slides(prs, [8] + list(range(18, 29)))
    print(f"after deletions: {len(prs.slides._sldIdLst)} slides")

    slides = prs.slides

    # 2. the date on the title slide
    for shape in slides[0].shapes:
        if shape.has_text_frame and "/2026" in shape.text_frame.text:
            shape.text_frame.paragraphs[0].runs[0].text = "30/11/2026"

    # 3. the two scatterplots on slide 7, rebuilt by R/22. the boxes are
    #    the ones the first deck used, so the slide's geometry is unchanged
    scatter = slides[6]
    remove_pictures(scatter)
    fit_picture(scatter, FIG / "scatter_rain_v2.png", (0.20, 1.12, 4.67, 3.50))
    fit_picture(scatter, FIG / "scatter_temp_v2.png", (5.08, 1.12, 4.67, 3.50))
    set_notes(
        scatter,
        "Rebuilt. The line is the population-weighted median PfPR in each "
        "of 12 bins holding equal numbers of people, rather than in fixed "
        "0.1-wide bins: with fewer than 2,000 one-degree cells carrying "
        "independent forecast information, narrow bins were mostly noise "
        "and the line lurched from bin to bin under every choice of "
        "statistic.\n\n"
        "The band is now a real 95% interval, from a bootstrap that "
        "resamples whole one-degree forecast cells. The first version "
        "shaded the interquartile range of pixels, which is a spread and "
        "not an interval, and was never labelled as either. A naive "
        "interval over pixels would have been far too narrow, because "
        "neighbouring 5 km pixels carry almost no independent information.",
    )

    # 4. the four forecast map slides, now at 9 to 12 (0-based 8 to 11)
    picture_slide(
        slides[8],
        "Rainfall Anomaly Forecast Map",
        "map_rain_anom_zero.png",
        notes=(
            "Same forecast as the first deck. The colour bar now breaks at "
            "zero, so the turning point between drier and wetter is on the "
            "scale rather than hidden inside a near-normal band."
        ),
    )
    picture_slide(
        slides[9],
        "Temperature Anomaly Forecast Map",
        "map_temp_anom_zero.png",
        notes=(
            "Zero is on the scale here too. No endemic district is forecast "
            "below it: the whole continent is on the warm side."
        ),
    )
    picture_slide(
        slides[10],
        "Rainfall Anomaly by District: Peak Month and Median",
        "map_rain_district_peak_median.png",
        notes=(
            "The first deck showed the peak forecast month and named its "
            "classes Much drier to Much wetter. The classes are now the "
            "numbers they always were, and the median of the window is "
            "shown beside the peak month.\n\n"
            "Two things changed in how the peak month is found. It is "
            "now taken over Nov 2026 to Mar 2027 only: script 09 searches "
            "every lead it holds, including the October initialisation "
            "month, and for 1,541 districts October was the month it "
            "returned - outside the window every title in this deck names. "
            "With both summaries on the same five months, the median is the "
            "smaller of the two in 93% of districts."
        ),
    )
    picture_slide(
        slides[11],
        "Rainfall, Transmission Bands and Population",
        "map_rain_bands_pop.png",
        notes=(
            "The rainfall panel is the median of the forecast window. The "
            "two band panels use WHO's transmission categories; the split "
            "below 10% into very low and low is a national adaptation. The "
            "fourth panel is WorldPop 2025 summed to the district."
        ),
    )

    # 4. the month-by-month slide goes in after them
    s = add_slide_at(prs, "Title Only", 12)
    picture_slide(
        s,
        "The Forecast Month by Month",
        "map_rain_monthly_range.png",
        notes=(
            "Five maps, one per forecast month, on the same scale, and "
            "below them how far apart districts are in each month. The "
            "spread counts districts, not people."
        ),
    )

    # 5. the interpretation that closes the forecast section
    set_body(slides[13], maps_paragraphs())

    # 6. the population section
    picture_slide(
        slides[15],
        "Population Across Malaria Transmission Bands",
        "fig_pop_by_band_mm.png",
        notes=(
            "The rainfall axis is millimetres a day, not standard "
            "deviations: a bar has to be readable without knowing which "
            "district it came from, and it is the median of the five "
            "forecast months. Zero is a class boundary on both panels, and "
            "the empty class under zero on the temperature panel is the "
            "finding."
        ),
    )

    s = add_slide_at(prs, "Title Only", 16)
    picture_slide(
        s,
        "Comparison Between Peak and Median Forecasts",
        "fig_pop_peak_median.png",
        notes=(
            "Four counts of the same population: under the peak month of "
            "the window and under its median, against the transmission band "
            "of 2015 and of 2025. Under the median the people pile up "
            "around zero; under the peak month they spread out."
        ),
    )

    picture_slide(
        slides[17],
        "Population at Risk by WHO Sub-Region",
        "fig_at_risk_subregion.png",
        notes=(
            "Wetter and drier are set on the median of the forecast "
            "window, not its peak. On the peak, which is what the first "
            "deck reported, the wetter group is 102 million people rather "
            "than 19 million; the previous slide shows that comparison in "
            "full.\n\n"
            "Two subregions are not drawn: the low-transmission countries "
            "of east and southern Africa, and the African countries of the "
            "WHO Eastern Mediterranean Region. Between them they hold "
            "under a tenth of a million people in either panel, so each "
            "would be a blank row. The remaining east and southern Africa "
            "bar is the high-transmission group.\n\n"
            "Countries are replaced by the subregions the World malaria "
            "report 2024 uses in Annex 3: west Africa (17 countries), "
            "central Africa (10), and the high (11) and low (6) "
            "transmission countries of east and southern Africa. The 2025 "
            "edition keeps the same four subregions but no longer prints "
            "the country lists, which is why the groupings are cited to "
            "2024 while the funding figures later in the deck are cited to "
            "2025. African countries in the WHO Eastern Mediterranean "
            "Region are shown as their own group. The second panel is "
            "forecast drier, not forecast hotter."
        ),
    )

    # a point smaller than the first interpretation slide: this one now
    # carries both the median and the peak-month counts
    set_body(slides[18], population_paragraphs(), size=SMALL_SIZE)

    # 7. the new section
    s = add_slide_at(prs, "Transition title slide navy", 19)
    set_title(s, "Past El Ninos, Nets and Funding")

    s = add_slide_at(prs, "Title Only", 20)
    picture_slide(
        s,
        "Prevalence Through Every El Nino Since 1993",
        "fig_enso_pfpr_history.png",
        notes=(
            "The modelled series is MAP's, on a fixed district set and a "
            "fixed population grid. The survey arm carries the 1990s, where "
            "no modelled surface exists.\n\n"
            "MAP's modelled surfaces begin in 2000, so the 1997-98 El Nino "
            "is carried by survey points alone, and those points are not a "
            "sample of Africa: where and how much surveying happened "
            "changes year to year, from about 100 African points in the mid "
            "1990s to over 3,000 in 2021. The line is a country-balanced "
            "index, averaging country rates rather than pooling children, "
            "which limits but does not remove that bias. Counts per year "
            "are in survey_pfpr_year_v2.csv."
        ),
    )

    s = add_slide_at(prs, "Title Only", 21)
    picture_slide(
        s,
        "Net Use Through Every El Nino",
        "fig_enso_itn_use.png",
        notes=(
            "Nets were not at scale in Africa before 2000, so no El Nino of "
            "the 1990s can be read here.\n\n"
            "Net use is driven by when mass campaigns happen, and campaigns "
            "follow grant cycles rather than the weather, so an El Nino "
            "difference measured this way is weak evidence on its own: in "
            "the El Nino year itself net use changes by +0.9 points (-2.6 "
            "to +4.4), an interval that spans zero.\n\n"
            "MAP's 2025 value repeats 2024 exactly, so it is carried "
            "forward in this release rather than independently estimated."
        ),
    )

    s = add_slide_at(prs, "Title and Bullets", 22)
    set_title(s, "Interpretation")
    paras, notes = history_paragraphs()
    set_body(s, paras, size=SMALL_SIZE)
    if notes:
        set_notes(s, notes)

    s = add_slide_at(prs, "Title Only", 23)
    picture_slide(
        s,
        "Malaria Funding Against the Population at Risk",
        "fig_funding_subregion.png",
        notes=(
            "Subregion totals from the World malaria report 2025, Annex 3. "
            "The 2024 totals exclude United States country allocations, so "
            "part of every fall shown is money that could not be placed."
        ),
    )

    s = add_slide_at(prs, "Title and Bullets", 24)
    set_title(s, "Interpretation")
    # a point smaller than the other interpretation slides: this one
    # carries five paragraphs of figures and will not fit at 14
    set_body(s, funding_paragraphs(), size=13)
    set_notes(s, FUNDING_NOTES)

    OUT.parent.mkdir(parents=True, exist_ok=True)
    prs.save(str(OUT))

    final = Presentation(str(OUT))
    print(f"wrote {OUT.name}: {len(final.slides._sldIdLst)} slides")
    for i, slide in enumerate(final.slides, 1):
        t = title_shape(slide)
        print(f"  {i:>2}  {slide.slide_layout.name:<28} {t.text_frame.text if t else ''}")


if __name__ == "__main__":
    build()
