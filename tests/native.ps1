[CmdletBinding()]
param([string]$ReportDir)
$ErrorActionPreference='Stop'
$root=(Resolve-Path (Join-Path $PSScriptRoot '..')).Path
if (!$ReportDir) { $ReportDir=Join-Path $root '.build/native' }
New-Item -ItemType Directory -Force -Path $ReportDir | Out-Null
$ReportDir=(Resolve-Path $ReportDir).Path
$sample=Join-Path $ReportDir ("probe-"+[Guid]::NewGuid())
$inputFile=Join-Path $ReportDir "field.json"
Set-Content -LiteralPath $inputFile -Encoding ascii -Value '{"end":310,"nt":6,"tail":0,"dr":0.4,"dz":2,"vector":false,"outer":85,"A":1,"B":2,"bidirectional":true,"selfConsistent":true}'
node (Join-Path $root 'MOS-Solve.cjs') field $inputFile $sample | Out-Null
if ($LASTEXITCODE -ne 0) {throw 'Failed to generate custom field'}
Copy-Item -LiteralPath (Join-Path $sample "view.csv") -Destination $ReportDir -Force
$emcSample=Join-Path $sample 'emc'
node (Join-Path $root 'MOS-Solve.cjs') emc (Join-Path $root 'examples/smoke38.json') $emcSample | Out-Null
if ($LASTEXITCODE -ne 0) {throw 'Failed to generate live Monte Carlo trace'}
$live=Join-Path $ReportDir 'emc-live'
New-Item -ItemType Directory -Force -Path $live | Out-Null
Get-ChildItem -LiteralPath $emcSample -File | Copy-Item -Destination $live -Force
$exe=Join-Path $root 'MOS-Studio.exe'
& $exe --verify $ReportDir | Out-Null
if ($LASTEXITCODE -ne 0) { throw "Desktop verification failed with $LASTEXITCODE" }
foreach ($view in 'record','memory','depth','iv','train','layer','scatter','delays','optics','screen','camera','pulse','gate','bands','lifetime','heating','suppression','s4') {
    $file=Get-Item (Join-Path $ReportDir "$view.png")
    if ($file.Length -lt 25000) {throw "Blank image for $view"}
}
node (Join-Path $PSScriptRoot 'native-verify.cjs') $ReportDir $sample
if ($LASTEXITCODE -ne 0) {throw "Native data verification failed"}
