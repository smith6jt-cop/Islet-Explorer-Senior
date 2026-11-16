# DRAFT — not sent; sending it is the maintainer's

Draft note for UFRC ticket `83810` (configuration reference `SYSCONFIG-8173`). Written
2026-11-16 by the Senior session. Nothing described here has been placed on the VM, and
nothing will be before the PI / data-owner confirmation below and UFRC's answer.

---

**Subject:** Request 83810: a second application on the development hostname — notice and questions

We would like to use the development hostname `devislet-explorer.rc.ufl.edu` for a second
application from the same laboratory and ask whether any of the following needs an
amendment to the request. Production (`islet-explorer.rc.ufl.edu`) is not changed in any way.

The architecture stays as built under this ticket: one Shiny container behind your proxy on
the same port, whole-site Basic Auth, the same scanned container image (no new image), a
read-only application bundle, a read-only data release, a read-only image folder answered by
your web server under the three existing image addresses, no outbound connection at run
time, no uploads, and the AI, Statistics and Inflammation features off. There is no new
container, process, port, proxy route or sign-in change.

Seven things differ from what the request describes:

1. **The application.** The development hostname was described as the staging place for
   release candidates of the reviewed Islet Explorer. We would run a different application
   there (the laboratory's IO60 explorer, same framework and container image). While it
   holds the hostname, the reviewed application cannot stage there; one command restores it.
2. **The dataset.** The request describes pancreas images and measurements derived from
   them. This dataset adds one tissue, pancreatic lymph node, and one data element, Xenium
   transcript-derived measurements. Donor metadata shown is disease status only. Access
   stays restricted to the study team (the development sign-in).
3. **The image format.** The request names OME-TIFF files. The image folder would hold JPEG
   tiles (with their `.dzi` index files) cut from the same images, plus one small synthetic
   OME-TIFF that our release tools require as a range-request test file. It is not tissue.
4. **The tab list.** Our documents name four tabs: Plot, Trajectory, Viewer, Spatial. This
   application adds Cohort, Neighborhoods, Xenium and Both.
5. **A second browser viewer in the application bundle.** Besides the existing image viewer,
   the bundle would carry a second one (TissUUmaps, static page and scripts, about 1,500
   vendored files, about 27 MB), served by the container like the first. It runs in the
   browser only; no viewer server runs on the VM.
6. **Whole-section cell positions reach the browser as application output.** For a viewed
   section, the application sends cell positions, cell classes and islet outlines to the
   browser over its existing connection. No data file is linked into the web folder; only
   image files are in the image folder.
7. **One access-log line per tile.** A tiled image produces many small requests, so the
   proxy access log grows by one line per tile viewed. Tile folders have opaque names (no
   donor identifier), and no address carries a query string or session token.

Questions:

- Does any of these seven need an amendment to the request or a further review, and if so,
  which?
- Is the access-log volume in item 7 acceptable, or is there a limit we should design to?
- Allocation `RC83797` is recorded as ending 2026-11-30. Is it continuing?

We will make no change on the VM for this until you have answered.

---

## Wording for the PI / data-owner confirmation of the IO60 display list

To be sent by the maintainer; the reply is kept with the release record. Not sent.

> We plan to show the following IO60 material on the access-restricted development site
> `devislet-explorer.rc.ufl.edu` (study-team sign-in only; not public, not the reviewer site).
> Please confirm in writing that this list is approved for that use, or tell us what to
> remove.
>
> **Tissues:** pancreas; pancreatic lymph node.
>
> **Data elements:**
> - PhenoCycler protein measurements and the cell typing derived from them;
> - Xenium transcript-derived measurements and the cell typing derived from them;
> - post-Xenium immunofluorescence (IF) of the same sections.
>
> **Donor metadata shown:** disease status only (no diabetes, autoantibody-positive, type 1
> diabetes). No age, sex, HLA, clinical values or dates are shown.
>
> Every result is labelled provisional and names the typing release it comes from. Images
> are shown as tiles cut from the section images. Nothing is downloadable beyond the tables
> and figures a card draws.
>
> Reply: "I confirm the IO60 display list above for the access-restricted development
> site," with your name and the date.
