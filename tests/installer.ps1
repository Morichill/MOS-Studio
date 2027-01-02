[CmdletBinding()]
param()
$ErrorActionPreference = 'Stop'
Set-StrictMode -Version Latest
$root = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
$pkg = Join-Path $root 'downloads\MOS-Studio-2.24.0.msi'
$sum = (Get-Content (Join-Path $root 'downloads\SHA256SUMS.txt') -Raw).Split(' ')[0]
if ((Get-FileHash $pkg).Hash -ne $sum) { throw 'MSI digest mismatch' }
$zip = Join-Path $root 'downloads\MOS-Studio-2.24.0-win.zip'
$zipHash = (Get-Content (Join-Path $root 'downloads\SHA256SUMS.txt'))[1].Split(' ')[0]
if ((Get-FileHash $zip).Hash -ne $zipHash) { throw 'ZIP digest mismatch' }
Add-Type -AssemblyName System.IO.Compression.FileSystem
$probe = Join-Path $root ('.build\payload-' + [Guid]::NewGuid())
$unpacked = Join-Path $probe 'portable'
New-Item -ItemType Directory -Force -Path $unpacked | Out-Null
$passivationFiles = @('docs/Passivation-2.21.md','docs/Passivation-2.21.pdf','docs/Anneal-2.21.md','docs/Transport-2.21.md',
    'examples/passivate41.json','examples/divacancy41.json','examples/pulse41.json','examples/infrared41.json')
$tables41 = @(Get-ChildItem (Join-Path $root 'data') -Filter '*.csv' -File |
    Where-Object Name -Match '41(-.*)?\.csv$' | ForEach-Object {'data/'+$_.Name})
$figures41 = @(Get-ChildItem (Join-Path $root 'docs/figures/v41') -Filter '*.png' -File | ForEach-Object {'docs/figures/v41/'+$_.Name})
if (!$figures41.Count) { throw 'No reference passivation figures' }
foreach ($table in 'anneal41','annealChecks41','transport41','passivate41-metrics','pulse41-thermal','infrared41-depth','divacancy41-iv') {
    if ($tables41 -notcontains "data/$table.csv") { throw "Missing reference table $table" }
}
$passivationFiles += $tables41 + $figures41
$compareFiles = @('docs/Compare-2.22.md','docs/Compare-2.22.pdf','docs/Centres-2.22.md','docs/Beams-2.22.md')
$tables42 = @(Get-ChildItem (Join-Path $root 'data') -Filter '*.csv' -File |
    Where-Object Name -Match '42(-.*)?\.csv$' | ForEach-Object {'data/'+$_.Name})
$figures42 = @(Get-ChildItem (Join-Path $root 'docs/figures/v42') -Filter '*.png' -File | ForEach-Object {'docs/figures/v42/'+$_.Name})
$exampleFiles = @(Get-ChildItem (Join-Path $root 'examples') -File |
    Where-Object Extension -In '.json','.csv' | ForEach-Object {'examples/'+$_.Name})
if (!$figures42.Count) { throw 'No reference comparison figures' }
if ($exampleFiles -notcontains 'examples/compare42.json') { throw 'Missing comparison example' }
foreach ($table in 'beamHallen42','beamElectron42','beamBridge42','beamChecks42','beamDepth42','beamGrid42','centres42','centreWave42',
    'compare42-metrics','compare42-depth','compare42-thermal','compare42-iv','compare42-micro') {
    if ($tables42 -notcontains "data/$table.csv") { throw "Missing reference table $table" }
}
$compareFiles += $tables42 + $figures42 + $exampleFiles
$oxygenFiles = @('docs/Oxygen-2.23.md','docs/Oxygen-2.23.pdf','docs/Scatter-2.23.md','docs/Source-2.23.md','docs/Weak-2.23.md')
$tables43 = @(Get-ChildItem (Join-Path $root 'data') -Filter '*.csv' -File |
    Where-Object Name -Match '(43|oxygen43-.+)\.csv$' | ForEach-Object {'data/'+$_.Name})
$figures43 = @(Get-ChildItem (Join-Path $root 'docs/figures/v43') -Filter '*.png' -File | ForEach-Object {'docs/figures/v43/'+$_.Name})
foreach ($name in 'oxygen43','oxygen43-damage','oxygen43-weak','oxygen43-pesola','oxygen43-edge') {
    if ($exampleFiles -notcontains "examples/$name.json") { throw "Missing oxygen example $name" }
}
foreach ($name in 'removed','new','layer','temperature','shift','damage','pesola') {
    if ($figures43 -notcontains "docs/figures/v43/oxygen-$name.png") { throw "Missing oxygen figure $name" }
}
foreach ($name in 'oxygen43-depth','oxygen43-metrics','oxygen43-iv','oxygen43-thermal','sourceRates43','scatterScale43') {
    if ($tables43 -notcontains "data/$name.csv") { throw "Missing reference table $name" }
}
$oxygenFiles += $tables43 + $figures43
$oxygenFiles += @('docs/Release-2.24.md','docs/Oxygen-2.24.md','docs/Oxygen-2.24.pdf','docs/Atom-2.24.md','docs/Search-2.24.md')
$tables44 = @(Get-ChildItem (Join-Path $root 'data') -Filter '*.csv' -File |
    Where-Object Name -Match '(44|oxygen44-.+)\.csv$' | ForEach-Object {'data/'+$_.Name})
$figures44 = @(Get-ChildItem (Join-Path $root 'docs/figures/v44') -Filter '*.png' -File | ForEach-Object {'docs/figures/v44/'+$_.Name})
foreach ($name in 'mesh44','axis44','oxygen44-metrics','oxygen44-depth','oxygen44-iv','oxygen44-thermal','oxygen44-axis-metrics','oxygen44-axis-depth','oxygen44-axis-iv','oxygen44-axis-thermal') {
    if ($tables44 -notcontains "data/$name.csv") { throw "Missing refined reference $name" }
}
foreach ($name in 'mesh','mobility','location','refined','fine-heat','nonlocal','absolute','well') {
    if ($figures44 -notcontains "docs/figures/v44/oxygen-$name.png") { throw "Missing mesh figure $name" }
}
foreach ($name in 'oxygen44','oxygen44-hot','oxygen44-axis','oxygen44-warm') {
    if ($exampleFiles -notcontains "examples/$name.json") { throw "Missing refined example $name" }
}
$oxygenFiles += $tables44 + $figures44
function Test-OxygenPayload([string]$Solver, [string]$Examples, [string]$Target) {
    $output = Join-Path $Target 'oxygen43'
    node $Solver oxygen (Join-Path $Examples 'oxygen43.json') $output | Out-Null
    if ($LASTEXITCODE -ne 0) { throw 'Packaged oxygen command failed' }
    $run = Get-Content -Raw -Encoding UTF8 (Join-Path $output 'summary.json') | ConvertFrom-Json
    if (($run.metrics.state -join ',') -ne 'before,dark,ideal,thermal,photo,both' -or
        $run.metrics[0].x_um -ne $run.parameters.center_um -or $run.metrics[2].created -ne 0 -or
        $run.metrics[5].newVO -le 0 -or $run.metrics[5].VO2 -le 0 -or $run.metrics[5].Tmax_K -ge 1685) {
        throw 'Incorrect packaged oxygen treatment'
    }
    foreach ($row in $run.metrics) {
        if ($row.muN -le 0 -or $row.muP -le 0 -or
            [Math]::Abs($row.VO - $row.oldVO - $row.newVO) -gt 1e-8 * [Math]::Max(1.0, [double]$row.VO) -or
            [Math]::Abs($row.VO2 - $row.oldVO2 - $row.newVO2) -gt 1e-8 * [Math]::Max(1.0, [double]$row.VO2)) {
            throw "Inconsistent oxygen population or transport in $($row.state)"
        }
    }
    foreach ($table in 'metrics','depth','thermal','iv') {
        if ((Get-Item -LiteralPath (Join-Path $output "$table.csv")).Length -eq 0) { throw "Empty oxygen table $table" }
    }
    # Low-cost test for the new schema in both installed and portable builds.
    # Retain the embedded grid level, replacing only the pulse with a dark control.
    $job = Get-Content -Raw -Encoding UTF8 (Join-Path $Examples 'oxygen44.json') | ConvertFrom-Json
    if ($job.bind_eV -ne 1 -or $job.refinement -notin 1,2,3,4) { throw 'Invalid refined oxygen example' }
    $job.energy_nJ = 0
    $inputFile = Join-Path $Target 'mesh-control.json'
    $job | ConvertTo-Json | Set-Content -LiteralPath $inputFile -Encoding ascii
    $control = Join-Path $Target 'mesh-control'
    node $Solver oxygen $inputFile $control | Out-Null
    if ($LASTEXITCODE) { throw 'Packaged refined dark control failed' }
    $report = Get-Content -Raw -Encoding UTF8 (Join-Path $control 'summary.json') | ConvertFrom-Json
    if ($report.parameters.refinement -ne $job.refinement -or $report.metrics.Count -ne 6 -or
        $report.metrics[1].state -ne 'dark' -or $report.metrics[5].state -ne 'both') {
        throw 'Unexpected refined dark control'
    }
    foreach ($field in 'atomPpmN','atomPpmP','atomSPpmN','atomSPpmP') {
        if ($null -eq $report.metrics[1].$field -or $null -eq $report.metrics[5].$field -or
            [Math]::Abs($report.metrics[5].$field - $report.metrics[1].$field) -gt 1e-8) {
            throw "Incorrect $field estimate for identical dark histories"
        }
    }
}
function Test-ComparePayload([string]$Solver, [string]$Examples, [string]$Target) {
    $output = Join-Path $Target 'compare42'
    node $Solver compare (Join-Path $Examples 'compare42.json') $output | Out-Null
    if ($LASTEXITCODE -ne 0) { throw 'Packaged compare command failed' }
    $run = Get-Content -Raw -Encoding UTF8 (Join-Path $output 'summary.json') | ConvertFrom-Json
    if (($run.metrics.state -join ',') -ne 'before,dark,laser,electron,proton,eLaser,pLaser' -or
        $run.metrics[0].x_um -ne 8 -or [Math]::Abs($run.proton.peak_um - 8) -gt 0.1 -or
        [Math]::Abs($run.proton.vacanciesPerParticle - 23.697) -gt 0.01 -or
        $run.proton.stoppedFraction -ne 1 -or $run.electron.stoppedFraction -ne 0 -or
        $run.electron.vacanciesPerParticle -le 0 -or $run.electron.balance -gt 1e-9 -or
        $run.proton.balance -gt 1e-9) {
        throw 'Incorrect packaged electron/proton comparison'
    }
    foreach ($table in 'metrics','depth','thermal','iv','micro') {
        if ((Get-Item -LiteralPath (Join-Path $output "$table.csv")).Length -eq 0) { throw "Empty comparison table $table" }
    }
}
function Test-PassivationPayload([string]$Solver, [string]$Examples, [string]$Target) {
    $output = Join-Path $Target 'passivate41'
    node $Solver passivate (Join-Path $Examples 'passivate41.json') $output | Out-Null
    if ($LASTEXITCODE -ne 0) { throw 'Packaged passivate command failed' }
    $run = Get-Content -Raw -Encoding UTF8 (Join-Path $output 'summary.json') | ConvertFrom-Json
    if ($run.metrics.Count -ne 3 -or $run.metrics[2].state -ne 'after' -or
        $run.metrics[2].x_um -ne 8 -or $run.flags -notcontains 'FROZEN_CHANNEL' -or
        [Math]::Abs($run.diagnostics.converted_pct - 18.27618) -gt 0.001 -or
        $run.diagnostics.deltaFixedN_pct -le 0 -or $run.diagnostics.delta_mV -ge 0) {
        throw 'Incorrect packaged 8 um annealing control'
    }
    foreach ($table in 'metrics','depth','thermal','kinetics','iv','tail','diagnostics') {
        if ((Get-Item -LiteralPath (Join-Path $output "$table.csv")).Length -eq 0) { throw "Empty passivation table $table" }
    }
}
function Test-ContactPayload([string]$Solver, [string]$Examples, [string]$Target) {
    $joint = Join-Path $Target 'joint40'
    node $Solver igbt (Join-Path $Examples 'joint40.json') $joint | Out-Null
    if ($LASTEXITCODE -ne 0) { throw 'Packaged igbt command failed' }
    $igbt = Get-Content -Raw -Encoding UTF8 (Join-Path $joint 'summary.json') | ConvertFrom-Json
    if ($igbt.metrics.Count -ne 3 -or [Math]::Abs($igbt.metrics[2].Vce_V-3.82991) -gt 0.0001 -or $igbt.flags -notcontains 'HYPOTHETICAL_RECOVERY') { throw 'Incorrect IGBT results' }
    $supply = Join-Path $Target 'supply39'
    $decay = Join-Path $Target 'decay39'
    node $Solver contacts (Join-Path $Examples 'contact39.json') $supply | Out-Null
    if ($LASTEXITCODE -ne 0) { throw 'Packaged contacts command failed' }
    $flux = Get-Content -Raw -Encoding UTF8 (Join-Path $supply 'summary.json') | ConvertFrom-Json
    if ($flux.mode -ne 'CONTACT_SUPPLY_ONLY' -or $flux.Sn_fd_mA -le $flux.Sn_mb_mA -or
        $flux.Sn_incoming_mA -lt 32 -or $flux.Sn_incoming_mA -gt 32.2) { throw 'Invalid electron bath' }
    node $Solver decay (Join-Path $Examples 'decay39.json') $decay (Join-Path $Examples 'decay39.csv') | Out-Null
    if ($LASTEXITCODE -ne 0) { throw 'Packaged decay command failed' }
    $fit = Get-Content -Raw -Encoding UTF8 (Join-Path $decay 'summary.json') | ConvertFrom-Json
    if ($fit.mode -ne 'POST_PEAK_REGRESSION' -or $fit.metrics.Count -ne 2 -or
        [Math]::Abs($fit.metrics[0].observed_pC - 2.19864) -gt 0.00001 -or
        $fit.metrics[1].testRMSE_mA -le $fit.metrics[0].testRMSE_mA) { throw 'Inconsistent charge forecast' }
    Write-Output "Contact supply and decay checks passed in $Target"
}
function Test-EmcPayload([string]$Solver, [string]$Example, [string]$Target) {
    node $Solver emc $Example $Target | Out-Null
    if ($LASTEXITCODE -ne 0) {throw 'Could not run packaged particle solver'}
    $result = Get-Content -Raw -Encoding UTF8 (Join-Path $Target 'summary.json') | ConvertFrom-Json
    if ($result.pairs -lt 120000 -or $result.pairs -gt 122000 -or $result.kcl_mA -gt 1e-7 -or
        $result.errorParticles -gt 1e-5 -or $result.peak_mA -le 0) { throw 'Packaged EMC violates reference checks' }
    Write-Output "EMC smoke test passed in $Target"
}
$portable = [IO.Compression.ZipFile]::OpenRead($zip)
try {
    foreach ($path in ($passivationFiles + $compareFiles + $oxygenFiles + 'docs/Release-2.21.md' + 'docs/Release-2.22.md' + 'docs/Release-2.23.md')) {
        if (!$portable.GetEntry($path)) { throw "Missing $path in portable ZIP" }
    }
    foreach ($path in 'docs/IGBT-2.20.pdf','docs/IGBT-2.20.md','docs/Gate-2.20.md','docs/Bulk-2.20.md','docs/figures/v40/igbt.png','data/gate40.csv','data/bulk40.csv','data/igbt40-mechanisms.csv','data/frontier40.csv','examples/laser40.json','examples/channel40.json','examples/igbt40.json','examples/joint40.json','MOS-Studio.exe','MOS-Solve.cjs','docs/EMC-2.19.pdf','docs/EMC-2.19.md','docs/Brief-2.19.pdf','examples/contact39.json','data/uncertainty39.csv','data/contacts39.csv','data/precision39.csv','data/axes39.csv','data/interaction39.csv','data/shape39.csv','docs/figures/v39/timing.png','docs/EMC-2.18.pdf','docs/Brief-2.18.pdf','docs/EMC-2.18.md','docs/figures/v38/bias.png','examples/teng38.json','data/cases38.csv','docs/Wang-2.16.pdf','data/march33.csv','examples/field33.json','data/exposure34.csv','data/wang34-observations.csv','examples/train34.json','docs/figures/v34/train.png','docs/figures/v36/bands.png','docs/figures/v37/current.png','docs/MOS-2.17.pdf','data/controls37.csv','examples/teng37.json','examples/borzdov37.json','data/wafer37.csv','data/match37.csv','data/runs36.csv','examples/bands36.json','docs/figures/v35/camera.png','data/dense35.csv','examples/plasma35.json') {
        if (!$portable.GetEntry($path)) { throw "Missing $path in portable ZIP" }
    }
    foreach ($entry in $portable.Entries) {
        $rel = $entry.FullName
        if ($rel -notmatch '^[a-zA-Z0-9._/-]+$' -or $rel.StartsWith('/') -or $rel.Contains('..')) { throw "Bad path: $rel" }
        $stream = $entry.Open()
        try { $actual = (Get-FileHash -InputStream $stream).Hash } finally { $stream.Dispose() }
        if ($actual -ne (Get-FileHash -LiteralPath (Join-Path $root $rel)).Hash) { throw "ZIP mismatch: $rel" }
    }
    Write-Output "Verified $($portable.Entries.Count) files in portable ZIP."
    foreach ($entryName in 'examples/oxygen44.json','examples/oxygen43.json','examples/compare42.json','examples/passivate41.json','examples/joint40.json','MOS-Solve.cjs','examples/smoke38.json','examples/contact39.json','examples/decay39.json','examples/decay39.csv') {
        $file = Join-Path $unpacked ([IO.Path]::GetFileName($entryName))
        [IO.Compression.ZipFileExtensions]::ExtractToFile($portable.GetEntry($entryName),$file)
    }
} finally {
    $portable.Dispose()
}
Test-OxygenPayload (Join-Path $unpacked 'MOS-Solve.cjs') $unpacked $unpacked
Test-ComparePayload (Join-Path $unpacked 'MOS-Solve.cjs') $unpacked $unpacked
Test-PassivationPayload (Join-Path $unpacked 'MOS-Solve.cjs') $unpacked $unpacked
Test-ContactPayload (Join-Path $unpacked 'MOS-Solve.cjs') $unpacked $unpacked
Test-EmcPayload (Join-Path $unpacked 'MOS-Solve.cjs') (Join-Path $unpacked 'smoke38.json') (Join-Path $unpacked 'output')
$dir = Join-Path $env:LOCALAPPDATA 'MOS Studio'
$menu = Join-Path ([Environment]::GetFolderPath('Programs')) 'MOS Studio'
$key = 'HKCU:\Software\Morichill\MOS Studio'
foreach ($p in @($dir,$menu,$key)) {
    if (Test-Path -LiteralPath $p) { throw "Existing user installation, not testing on this profile: $p" }
}
function Invoke-StudioMsi([string]$Action) {
    $log = Join-Path $root ".build\msi-$Action.log"
    $process = Start-Process -FilePath "$env:SystemRoot\System32\msiexec.exe" -WindowStyle Hidden -Wait -PassThru -ArgumentList "/$Action `"$pkg`" /qn /norestart /l*v `"$log`""
    if ($process.ExitCode -ne 0) { throw "Windows Installer exit $($process.ExitCode). See $log" }
}
New-Item -ItemType Directory -Force -Path (Join-Path $root '.build') | Out-Null
Invoke-StudioMsi 'i'
try {
    if ((Get-ItemPropertyValue $key -Name Version) -ne '2.24.0') { throw 'Wrong version' }
    $shell = New-Object -ComObject WScript.Shell
    $links = @{'MOS Studio - IGBT'='MOS-Studio.exe';'MOS Studio - IGBT Report'='docs\IGBT-2.20.pdf';'MOS Studio - EMC'='MOS-Studio.exe';'MOS Studio - EMC Report'='docs\EMC-2.19.pdf';'MOS Studio'='MOS-Studio.exe';'MOS Studio - MOS 2D'='MOS-Studio.exe';'MOS Studio - MOS'='docs\MOS-2.17.pdf';'MOS Studio - Physics'='docs\Physics.pdf';'MOS Studio - Tutorial'='docs\Tutorial.pdf';'MOS Studio - Wang'='docs\Wang-2.16.pdf'}
    $links['MOS Studio - Passivation'] = 'MOS-Studio.exe'
    $links['MOS Studio - Passivation Report'] = 'docs\Passivation-2.21.pdf'
    $links['MOS Studio - Compare'] = 'MOS-Studio.exe'
    $links['MOS Studio - Compare Report'] = 'docs\Compare-2.22.pdf'
    $links['MOS Studio - Oxygen'] = 'MOS-Studio.exe'
    $links['MOS Studio - Oxygen Report'] = 'docs\Oxygen-2.24.pdf'
    foreach ($entry in $links.GetEnumerator()) {
        $path = Join-Path $menu ($entry.Key+'.lnk')
        if (!(Test-Path -LiteralPath $path) -or $shell.CreateShortcut($path).TargetPath -ne (Join-Path $dir $entry.Value)) { throw "Bad shortcut: $path" }
    }
    $oxygenLink = $shell.CreateShortcut((Join-Path $menu 'MOS Studio - Oxygen.lnk'))
    if ($oxygenLink.Arguments -ne '--oxygen' -or $oxygenLink.WorkingDirectory.TrimEnd('\') -ne $dir) {
        throw 'Incorrect oxygen shortcut'
    }
    $compareLink = $shell.CreateShortcut((Join-Path $menu 'MOS Studio - Compare.lnk'))
    if ($compareLink.Arguments -ne '--compare' -or $compareLink.WorkingDirectory.TrimEnd('\') -ne $dir) {
        throw 'Incorrect comparison shortcut'
    }
    $annealLink = $shell.CreateShortcut((Join-Path $menu 'MOS Studio - Passivation.lnk'))
    if ($annealLink.Arguments -ne '--anneal' -or $annealLink.WorkingDirectory.TrimEnd('\') -ne $dir) {
        throw 'Incorrect passivation shortcut'
    }
    $powerLink = $shell.CreateShortcut((Join-Path $menu 'MOS Studio - IGBT.lnk'))
    if ($powerLink.Arguments -ne '--igbt') { throw 'Incorrect IGBT shortcut' }
    $emcLink = $shell.CreateShortcut((Join-Path $menu 'MOS Studio - EMC.lnk'))
    if ($emcLink.Arguments -ne '--emc' -or $emcLink.WorkingDirectory.TrimEnd('\') -ne $dir) { throw 'Incorrect EMC shortcut' }
    $mosLink = $shell.CreateShortcut((Join-Path $menu 'MOS Studio - MOS 2D.lnk'))
    if ($mosLink.Arguments -ne '--mos' -or $mosLink.WorkingDirectory.TrimEnd('\') -ne $dir) {
        throw 'MOS 2D shortcut launches the wrong view or has the wrong working directory'
    }
    $payload = @(Get-ChildItem -LiteralPath $dir -File -Recurse)
    if ($payload.Count -lt 30) { throw 'Incomplete installation' }
    $required = @('examples\wangPupil.json','examples\wangFull.json','data\full-base.csv','data\full-window.csv','data\full-mesh.csv','data\full-weak.csv','data\full-deep-weak.csv','data\full-adaptive.csv','data\radial30-strong.csv','data\radial30-delay.csv','data\radial30-weak.csv','data\radial30-linear.csv','data\radial30-phase.csv','data\radial30-entrance.csv','data\radial30-reference.csv','data\pupil31-linear.csv','data\pupil31-weak.csv','data\pupil31-positive.csv','data\pupil31-corrected.csv','data\pupil31-pupil.csv','data\pupil31-delay.csv','data\pupil31-delay-fine.csv','data\radiation32.csv','data\track32-front.csv','data\track32-rear.csv','data\ramo32-front.csv','data\ramo32-rear.csv','data\photo32.csv','data\tct32.csv','data\scan32.csv','data\oxide32.csv','data\emission32.csv','data\slab32.csv','data\photon32.csv','data\linear32.csv','data\strong32.csv','data\strong32-status.json','data\full-controls.csv','data\full-reference.csv','examples\wangSurface.json','data\surface-base.csv','data\surface-window.csv','data\surface-mesh.csv','data\surface-weak.csv','data\surface-dose.csv','data\surface-reference.csv','data\causal-base.csv','data\causal-fine.csv','data\causal-control.csv','data\causal-weak.csv','data\causal-moderate.csv','examples\wangCausal.json','data\wang-grid.csv','data\wang-fine-grid.csv','data\wang-weak-grid.csv','examples\wangConverge.json','examples\mosPair.json','examples\wangPair.json','data\rev23.json','examples\fastFreeze.json','examples\wangMotion.json','examples\wangFront.json','examples\meltCycle.json','data\rev24.json','data\rev25.json')
    $required += @('docs\IGBT-2.20.pdf','docs\IGBT-2.20.md','docs\Gate-2.20.md','docs\Bulk-2.20.md','docs\figures\v40\igbt.png','data\gate40.csv','data\bulk40.csv','data\igbt40-mechanisms.csv','data\frontier40.csv','examples\laser40.json','examples\channel40.json','examples\igbt40.json','examples\joint40.json')
    $required += @('docs\EMC-2.19.pdf','docs\EMC-2.19.md','docs\Brief-2.19.pdf','examples\contact39.json','data\window39.csv','data\contacts39.csv','data\precision39.csv','data\axes39.csv','data\interaction39.csv','data\shape39.csv','docs\figures\v39\timing.png','docs\EMC-2.18.pdf','docs\Brief-2.18.pdf','docs\EMC-2.18.md','examples\smoke38.json','examples\relax38.json','examples\teng38.json','examples\borzdov38.json','data\teng38.csv','data\steps38.csv','data\cases38.csv','data\mechanisms38.csv')
    foreach ($manifest in @('data\rev23.json','data\rev24.json','data\rev25.json')) {
        $series = Get-Content -Raw -Encoding UTF8 (Join-Path $root $manifest) | ConvertFrom-Json
        foreach ($name in $series.PSObject.Properties.Name) { $required += "data\$name.csv" }
    }
    $required += @('MOS-Solve.cjs','docs\MOS-2.17.pdf','data\fields37.csv','data\channel37.csv','examples\well37.json','examples\rays37.json','data\series37.csv','data\trace37.csv','data\retest37.csv','data\shots37.csv','examples\layers37.json','examples\identify37.json','data\inverse37.csv','data\layers37.csv','data\partition37.csv','examples\pmos37.json','examples\bulk37.json','examples\soi37.json','data\runs36.csv','data\image36.csv','data\bands36.csv','data\criteria36.csv','data\probe36.csv','examples\field36.json','examples\bands36.json','data\dense35.csv','data\image35.csv','data\optics35.csv','data\criteria35.csv','data\probe35.csv','examples\dense35.json','examples\plasma35.json','data\exposure34.csv','data\history34.csv','data\probe34.csv','data\layers34.csv','data\nano34.csv','examples\train34.json','data\march33.csv','data\march33-axis.csv','data\sites33.csv','data\record33-range.csv','examples\field33.json','examples\record33.json')
    $required += $passivationFiles + $compareFiles + $oxygenFiles
    foreach ($rel in $required) {
        if (!(Test-Path -LiteralPath (Join-Path $dir $rel) -PathType Leaf)) { throw "Missing file: $rel" }
    }
    foreach ($file in $payload) {
        $original = Join-Path $root $file.FullName.Substring($dir.Length+1)
        if ((Get-FileHash -LiteralPath $original).Hash -ne (Get-FileHash -LiteralPath $file.FullName).Hash) { throw "Mismatch: $original" }
    }
    Write-Output "Verified $($payload.Count) files and $($links.Count) Start menu shortcuts."
    $live = Join-Path $probe 'emc-live'
    Test-OxygenPayload (Join-Path $dir 'MOS-Solve.cjs') (Join-Path $dir 'examples') $probe
    foreach ($table in 'metrics','depth','thermal','iv') {
        $relative = "oxygen43\$table.csv"
        if ((Get-FileHash (Join-Path $unpacked $relative)).Hash -ne (Get-FileHash (Join-Path $probe $relative)).Hash) {
            throw "MSI and portable builds produced different oxygen results in $table"
        }
    }
    Test-ComparePayload (Join-Path $dir 'MOS-Solve.cjs') (Join-Path $dir 'examples') $probe
    foreach ($table in 'metrics','depth','thermal','iv','micro') {
        $relative = "compare42\$table.csv"
        if ((Get-FileHash (Join-Path $unpacked $relative)).Hash -ne (Get-FileHash (Join-Path $probe $relative)).Hash) {
            throw "MSI and portable builds produced different comparison results in $table"
        }
    }
    Test-PassivationPayload (Join-Path $dir 'MOS-Solve.cjs') (Join-Path $dir 'examples') $probe
    if ((Get-FileHash (Join-Path $unpacked 'passivate41\depth.csv')).Hash -ne (Get-FileHash (Join-Path $probe 'passivate41\depth.csv')).Hash) {
        throw 'MSI and portable builds produced different annealed profiles'
    }
    Test-ContactPayload (Join-Path $dir 'MOS-Solve.cjs') (Join-Path $dir 'examples') $probe
    Test-EmcPayload (Join-Path $dir 'MOS-Solve.cjs') (Join-Path $dir 'examples\smoke38.json') $live
    & (Join-Path $dir 'MOS-Studio.exe') --verify-emc $probe | Out-Null
    if ($LASTEXITCODE -ne 0 -or !(Test-Path -LiteralPath (Join-Path $probe 'emc-spectrum.png'))) {
        throw 'Installed Monte Carlo lab failed to display the smoke test'
    }
    if ((Get-FileHash (Join-Path $unpacked 'output\trace.csv')).Hash -ne (Get-FileHash (Join-Path $live 'trace.csv')).Hash) {
        throw 'MSI and portable builds produced different traces'
    }
} finally {
    Invoke-StudioMsi 'x'
}
foreach ($p in @($dir,$menu,$key)) {
    if (Test-Path -LiteralPath $p) { throw "Uninstall left files or configuration: $p" }
}
Write-Output 'Uninstall passed.'
