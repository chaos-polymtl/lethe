# SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

"""Gallery of the documented examples.

All the information comes from ``examples/examples.yaml``. The extension
provides two directives:

``.. example-gallery:: [category[/subcategory]]``
    A grid of cards (thumbnail, title, description and badges), optionally
    restricted to one category or subcategory. ``_static/example_gallery.js``
    adds the filters.

``.. example-overview::``
    A graphviz diagram of the categories and subcategories with the number of
    examples in each.

Reduced copies of the thumbnails are written to ``_gallery_thumbs/`` when the
builder starts, and every example page must have an entry in the YAML file:
any inconsistency is reported as a warning, which fails the ``-W`` build.
"""

import os
from pathlib import Path

import yaml
from docutils import nodes
from docutils.parsers.rst import directives
from PIL import Image
from sphinx.addnodes import pending_xref
from sphinx.ext.graphviz import graphviz
from sphinx.util import logging
from sphinx.util.docutils import SphinxDirective

logger = logging.getLogger(__name__)

EXAMPLES_DIR = "examples"
METADATA_FILE = "examples.yaml"
THUMBNAIL_DIR = "_gallery_thumbs"
THUMBNAIL_WIDTH = 480
THUMBNAIL_QUALITY = 85
DIMENSIONS = ("2D", "3D")
REQUIRED_KEYS = ("doc", "title", "description", "category", "dimension",
                 "solvers", "topics")

# Example pages are examples/<category>/<example>/<page>; the shallower
# examples/... documents are category and subcategory index pages.
EXAMPLE_PAGE_DEPTH = 4


def metadata_path(app):
    return Path(app.srcdir) / EXAMPLES_DIR / METADATA_FILE


def thumbnail_name(example):
    """Name of the reduced thumbnail of an example, unique per example."""
    suffix = ".svg" if example["thumbnail"].lower().endswith(".svg") else ".jpg"
    return example["doc"].replace("/", "__") + suffix


def load_metadata(app):
    """Read and validate the YAML file once per build."""
    if hasattr(app, "_example_gallery_metadata"):
        return app._example_gallery_metadata

    path = metadata_path(app)
    with open(path, encoding="utf-8") as stream:
        metadata = yaml.safe_load(stream)

    categories = {c["id"]: c for c in metadata["categories"]}
    topics = metadata["topics"]
    solvers = metadata["solvers"]
    seen = set()
    # Entries that cannot be placed in the gallery are reported and dropped.
    valid_examples = []
    for example in metadata["examples"]:
        name = example.get("doc", "<entry without doc>")
        missing = [k for k in REQUIRED_KEYS if k not in example]
        if missing:
            logger.warning("%s: example %s is missing %s", path, name,
                           ", ".join(missing))
            continue
        if name in seen:
            logger.warning("%s: example %s is listed twice", path, name)
            continue
        seen.add(name)
        category = categories.get(example["category"])
        if category is None:
            logger.warning("%s: example %s has the unknown category '%s'; "
                           "use one of: %s", path, name, example["category"],
                           ", ".join(categories))
            continue
        subcategories = [s["id"] for s in category.get("subcategories", [])]
        if example.get("subcategory") not in (subcategories or [None]):
            logger.warning(
                "%s: example %s has subcategory '%s', but category '%s' "
                "expects one of: %s", path, name, example.get("subcategory"),
                example["category"], ", ".join(subcategories) or "none")
        for dimension in example["dimension"]:
            if dimension not in DIMENSIONS:
                logger.warning("%s: example %s has the unknown dimension "
                               "'%s'; use one of: %s", path, name, dimension,
                               ", ".join(DIMENSIONS))
        for topic in example["topics"]:
            if topic not in topics:
                logger.warning("%s: example %s has the unknown topic '%s'; "
                               "use one of: %s, or add it to 'topics'", path,
                               name, topic, ", ".join(topics))
        for solver in example["solvers"]:
            if solver not in solvers:
                logger.warning("%s: example %s has the unknown solver '%s'; "
                               "use one of: %s, or add it to 'solvers'", path,
                               name, solver, ", ".join(solvers))
        thumbnail = example.get("thumbnail")
        if thumbnail and not (path.parent / thumbnail).is_file():
            logger.warning("%s: thumbnail %s of example %s does not exist",
                           path, thumbnail, name)
            del example["thumbnail"]
        valid_examples.append(example)

    metadata["examples"] = valid_examples
    app._example_gallery_metadata = metadata
    return metadata


def make_thumbnails(app):
    """Write a reduced copy of every thumbnail, if missing or outdated.

    Raster images are flattened on a white background and saved as JPEG, since
    the full-size images (some over 1 MB) would make the gallery slow to load.
    SVG images are copied unchanged.
    """
    metadata = load_metadata(app)
    source_dir = metadata_path(app).parent
    output_dir = Path(app.srcdir) / THUMBNAIL_DIR
    output_dir.mkdir(exist_ok=True)
    for example in metadata["examples"]:
        if "thumbnail" not in example:
            continue
        source = source_dir / example["thumbnail"]
        target = output_dir / thumbnail_name(example)
        # A copy carries the modification time of its source, so that both an
        # edited image and a newly chosen one are detected.
        source_mtime = source.stat().st_mtime_ns
        if target.exists() and target.stat().st_mtime_ns == source_mtime:
            continue
        if target.suffix == ".svg":
            target.write_bytes(source.read_bytes())
            os.utime(target, ns=(source_mtime, source_mtime))
            continue
        try:
            image = Image.open(source)
        except Image.DecompressionBombError:
            logger.warning("thumbnail %s of example %s is too large to be "
                           "reduced; choose a smaller image", source,
                           example["doc"])
            del example["thumbnail"]
            continue
        with image:
            image = image.convert("RGBA")
            background = Image.new("RGBA", image.size, "white")
            image = Image.alpha_composite(background, image).convert("RGB")
            if image.width > THUMBNAIL_WIDTH:
                height = round(image.height * THUMBNAIL_WIDTH / image.width)
                image = image.resize((THUMBNAIL_WIDTH, height),
                                     Image.Resampling.LANCZOS)
            image.save(target, "JPEG", quality=THUMBNAIL_QUALITY,
                       optimize=True)
        os.utime(target, ns=(source_mtime, source_mtime))


def class_name(group, value):
    """CSS class marking a card as matching one filter value."""
    return nodes.make_id(f"f-{group}-{value}")


def doc_reference(refdoc, target, text):
    """Cross-reference to a document: relative link, warning if missing."""
    reference = pending_xref("", refdomain="std", reftype="doc",
                             reftarget="/" + target, refexplicit=True,
                             refwarn=True, refdoc=refdoc)
    reference += nodes.inline(text, text)
    return reference


class ExampleGallery(SphinxDirective):
    """Grid of example cards, optionally restricted to one (sub)category."""

    optional_arguments = 1

    def run(self):
        app = self.env.app
        metadata = load_metadata(app)
        self.env.note_dependency(str(metadata_path(app)))
        categories = {c["id"]: c for c in metadata["categories"]}
        category, _, subcategory = (self.arguments[0] if self.arguments
                                    else "").partition("/")
        if category and category not in categories:
            raise self.error(f"Unknown example category '{category}'; use "
                             f"one of: {', '.join(categories)}")
        if subcategory:
            subcategories = [
                s["id"] for s in categories[category].get("subcategories", [])
            ]
            if subcategory not in subcategories:
                raise self.error(
                    f"Unknown subcategory '{subcategory}' of example category "
                    f"'{category}'; use one of: "
                    f"{', '.join(subcategories) or 'none'}")

        gallery = nodes.container(classes=["example-gallery"])
        if not category:
            gallery["classes"].append("example-gallery-all")
        for example in metadata["examples"]:
            if category and example["category"] != category:
                continue
            if subcategory and example.get("subcategory") != subcategory:
                continue
            gallery += self.card(example, categories, metadata["topics"])
        return [gallery]

    def card(self, example, categories, topics):
        category = categories[example["category"]]
        badges = [("category", example["category"], category["title"])]
        badges += [("topic", t, topics.get(t, t)) for t in example["topics"]]
        badges += [("dimension", d, d) for d in example["dimension"]]
        badges += [("solver", s, s) for s in example["solvers"]]

        card = nodes.container(
            classes=["example-card"] + [class_name(g, v) for g, v, _ in badges])

        thumbnail = nodes.container(classes=["example-card-thumbnail"])
        if "thumbnail" in example:
            uri = f"/{THUMBNAIL_DIR}/{thumbnail_name(example)}"
            thumbnail += nodes.image(uri=uri, alt=example["title"])
        else:
            thumbnail["classes"].append("example-card-placeholder")
            thumbnail += nodes.inline(text=category["title"])
        card += thumbnail

        title = nodes.paragraph(classes=["example-card-title"])
        title += doc_reference(self.env.docname,
                               f"{EXAMPLES_DIR}/{example['doc']}",
                               example["title"])
        card += title
        card += nodes.paragraph(text=example["description"],
                                classes=["example-card-description"])

        badge_line = nodes.paragraph(classes=["example-card-badges"])
        for group, value, label in badges:
            badge_line += nodes.inline(
                text=label,
                classes=["example-badge", f"example-badge-{group}",
                         class_name(group, value)])
            badge_line += nodes.Text(" ")
        card += badge_line
        return card


class ExampleOverview(SphinxDirective):
    """Diagram of the example categories and subcategories."""

    option_spec = {"alt": directives.unchanged}

    def run(self):
        app = self.env.app
        metadata = load_metadata(app)
        self.env.note_dependency(str(metadata_path(app)))

        def url(target):
            return app.builder.get_relative_uri(self.env.docname,
                                                f"{EXAMPLES_DIR}/{target}")

        def count(category, subcategory=None):
            return sum(1 for e in metadata["examples"]
                       if e["category"] == category and
                       (subcategory is None or
                        e.get("subcategory") == subcategory))

        lines = [
            "digraph examples_overview {",
            '  graph [bgcolor="transparent", ranksep=1.2, nodesep=0.15];',
            "  node [fontname=Arial, fontsize=16, shape=box, "
            "fontcolor=royalblue, color=royalblue, height=0.6];",
            "  edge [color=royalblue];",
            '  rankdir="LR";',
            f'  examples [label="Examples ({len(metadata["examples"])})"];',
        ]
        for category in metadata["categories"]:
            node = nodes.make_id("category-" + category["id"]).replace("-", "_")
            lines.append(
                f'  {node} [label="{category["title"]} '
                f'({count(category["id"])})", href="{url(category["doc"])}", '
                f'target="_top"];')
            lines.append(f"  examples -> {node};")
            for subcategory in category.get("subcategories", []):
                child = nodes.make_id(
                    f"sub-{category['id']}-{subcategory['id']}").replace(
                        "-", "_")
                target = subcategory.get("doc", category["doc"])
                lines.append(
                    f'  {child} [label="{subcategory["title"]} '
                    f'({count(category["id"], subcategory["id"])})", '
                    f'href="{url(target)}", target="_top"];')
                lines.append(f"  {node} -> {child};")
        lines.append("}")

        node = graphviz()
        node["code"] = "\n".join(lines)
        node["options"] = {"docname": self.env.docname}
        node["alt"] = self.options.get("alt", "Overview of the example categories")
        return [node]


def check_consistency(app, env):
    """Warn about example pages that are missing from the YAML file."""
    metadata = load_metadata(app)
    listed = {f"{EXAMPLES_DIR}/{e['doc']}" for e in metadata["examples"]}
    for docname in sorted(env.found_docs):
        parts = docname.split("/")
        if (parts[0] == EXAMPLES_DIR and len(parts) == EXAMPLE_PAGE_DEPTH and
                docname not in listed):
            logger.warning("example page %s has no entry in %s; add one so "
                           "that it appears in the example gallery", docname,
                           metadata_path(app), location=docname)
    for docname in sorted(listed - env.found_docs):
        logger.warning("%s lists %s, which is not a document",
                       metadata_path(app), docname)


def setup(app):
    app.setup_extension("sphinx.ext.graphviz")
    app.add_directive("example-gallery", ExampleGallery)
    app.add_directive("example-overview", ExampleOverview)
    app.connect("builder-inited", make_thumbnails)
    app.connect("env-check-consistency", check_consistency)
    app.add_js_file("example_gallery.js")
    app.add_css_file("example_gallery.css")
    return {"version": "1.0", "parallel_read_safe": True,
            "parallel_write_safe": True}
