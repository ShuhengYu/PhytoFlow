# PhytoFlow third-party notices

The [MIT license](LICENSE) covers PhytoFlow's own code. Each redistributed
component retains its own copyrights, terms and disclaimers. Keep this file,
the license texts and the component inventory with copies of the software.

## Desktop packages

In builds with integrated notices, open RUNTIME_NOTICES.txt and
RUNTIME_COMPONENTS.json in the application's _internal directory on Windows
and Linux, or Contents/Resources inside the macOS application. They are
generated before signing, from the build inputs. The index maps components to
the SHA-256 digests of the original notice files. Multiple packages can share a
text. Supplementary texts may also cover optional components. Use the actual
package's inventory when checking a version.

The panel composer uses Matplotlib for vector PDF drawing and pypdf
(BSD-3-Clause) for independent structural checks. fontTools inspects local
font permissions and Pillow handles raster output. Retain each package's
notices. A locally installed typeface is subject to the provider's license.
Check font rights before sharing editable outputs or embedding typefaces.
The application does not distribute the user's system font files.

For the refreshed 0.5.2 binaries built from 81f9b8e, see the companion archive
PhytoFlow-v0.5.2-Third-Party-Notices.zip on the
[release page](https://github.com/ShuhengYu/PhytoFlow/releases/tag/v0.5.2).
Match the four original binary digests in that archive. The original embedded
table is incomplete and is superseded by this companion.

* Python, installed Python libraries, PyInstaller and the binary libraries and
  fonts shipped in scientific wheels have separate terms. Consult the Python
  distribution, the wheel license files and the bundled font credits.
* The Windows program uses the Microsoft WebView2 SDK through pywebview.
  The Microsoft SDK license and notices accompany the relevant DLLs. The Edge
  browser runtime is a separate system prerequisite. Windows runtime files
  remain subject to Microsoft's terms.
* Linux packages can include Ubuntu shared libraries, GTK bindings and
  introspection data. See the corresponding Ubuntu copyright files, common
  license texts and source package links. Some libraries use the LGPL or GPL.
  Users may replace or debug covered components as their licenses permit.
  Rebuild instructions and application source are in the project repository.
* macOS uses PyObjC bindings to access the system WebKit framework. OS
  frameworks and an embedded browser engine are distinct from the bindings.

## Tools obtained separately

External analysis programs and R packages are invoked in user-managed
environments. Their licensing, citation, commercial use and redistribution
conditions vary by version. The application license grants no rights to
third-party software, reference data or publications. Check the actual tool or
package release before installing or redistributing it.

Examples include fastp, Salmon, HISAT2, SAMtools, featureCounts (Subread),
DESeq2, edgeR, HMMER, BLAST+, MAFFT, IQ-TREE, FastTree, OrthoFinder,
DIAMOND, MCL, FastME, MMseqs2, minimap2 and SyRI. This is a usage
guide, not a list of binaries in an installer. See the plugins for the commands
and version records. Optional comparison software such as TBtools-II is not
included in the desktop downloads.
