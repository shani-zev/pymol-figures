# Render all bundled example systems (stills + animations) at full quality.
# Run from the folder where you want the out/ directory.
$skill = Join-Path $PSScriptRoot ".."
foreach ($p in "gpcr", "sarscov2", "cotb2") {
    python (Join-Path $skill "run.py") --preset $p --recipes all
}
