[CmdletBinding()]
param([string]$ReportDir, [string]$Executable)
$ErrorActionPreference='Stop'
Set-StrictMode -Version 2
$root = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
if (!$Executable) { $Executable = Join-Path $root 'MOS-Studio.exe' }
if (!$ReportDir) { $ReportDir = Join-Path $root '.build/oxygen-native' }

# Only the executable and the bundled solver are present. Embedded runs must
# work without access to the repository, including in a path with spaces.
$work = Join-Path $ReportDir ('Oxygen in silicon ' + [Guid]::NewGuid().ToString('N'))
New-Item -ItemType Directory -Path $work -Force | Out-Null
$work = (Resolve-Path $work).Path
$report = Join-Path $work 'report'
$exe = Join-Path $work 'MOS-Studio.exe'
Copy-Item -LiteralPath $Executable -Destination $exe
Copy-Item -LiteralPath (Join-Path $root 'MOS-Solve.cjs') -Destination $work
& $exe --verify-oxygen $report | Out-Null
if ($LASTEXITCODE) {
    $errorPath = Join-Path $report 'error.txt'
    if (Test-Path -LiteralPath $errorPath) { throw (Get-Content -LiteralPath $errorPath -Raw -Encoding UTF8) }
    throw "Oxygen lab verification failed with $LASTEXITCODE"
}

function Assert-OxygenValue($Actual, $Expected, [string]$Name, [double]$Tolerance=1e-10) {
    if ([string]::IsNullOrEmpty($Actual) -or [string]::IsNullOrEmpty($Expected)) { throw "Missing $Name" }
    $a = [double]$Actual
    $b = [double]$Expected
    if ([Math]::Abs($a - $b) -gt $Tolerance * [Math]::Max(1e-260, [Math]::Abs($b)) -or
        [double]::IsInfinity($a) -or [double]::IsNaN($a) -or [double]::IsInfinity($b) -or [double]::IsNaN($b)) {
        throw "$Name differs ($a vs $b)"
    }
}

function Assert-OxygenInput($Actual, $Expected, [string]$Name) {
    foreach ($key in $Expected.PSObject.Properties.Name) {
        if ($key -in 'alphaMode','propagation') {
            if ($Actual.$key -cne $Expected.$key) { throw "$Name changed $key" }
        } else {
            Assert-OxygenValue $Actual.$key $Expected.$key "$Name $key"
        }
    }
}
$example = Get-Content -LiteralPath (Join-Path $root 'examples/oxygen43.json') -Raw -Encoding UTF8 | ConvertFrom-Json
$actual = Get-Content -LiteralPath (Join-Path $report 'oxygen-input.json') -Raw -Encoding UTF8 | ConvertFrom-Json
Assert-OxygenInput $actual $example 'Reference'
Assert-OxygenValue $actual.refinement 0 'Legacy refinement'
Assert-OxygenValue $actual.beta_cmGW -1 'Automatic two-photon coefficient'
$refinedExample = Get-Content -LiteralPath (Join-Path $root 'examples/oxygen44.json') -Raw -Encoding UTF8 | ConvertFrom-Json
$selected = Get-Content -LiteralPath (Join-Path $report 'oxygen-mesh-input.json') -Raw -Encoding UTF8 | ConvertFrom-Json
Assert-OxygenInput $selected $refinedExample 'Grid series'
$hot = Get-Content -LiteralPath (Join-Path $root 'examples/oxygen44-hot.json') -Raw -Encoding UTF8 | ConvertFrom-Json
$loadedHot = Get-Content -LiteralPath (Join-Path $report 'oxygen-high-beta.json') -Raw -Encoding UTF8 | ConvertFrom-Json
Assert-OxygenInput $loadedHot $hot 'Warm optics control'
$axis = Get-Content -LiteralPath (Join-Path $root 'examples/oxygen44-axis.json') -Raw -Encoding UTF8 | ConvertFrom-Json
$loadedAxis = Get-Content -LiteralPath (Join-Path $report 'oxygen-axis.json') -Raw -Encoding UTF8 | ConvertFrom-Json
Assert-OxygenInput $loadedAxis $axis 'Axis control'
if ($selected.bind_eV -ne 1 -or $selected.refinement -notin 1,2,3,4) { throw 'Incorrect mesh example' }
$prefix = Join-Path $root 'data/oxygen43-'
$finePrefix = Join-Path $root 'data/oxygen44-'
$zeroDir = Join-Path $report 'oxygen-zero-run/output'
$damageDir = Join-Path $report 'oxygen-damage-run/output'
$pesolaDir = Join-Path $report 'oxygen-pesola-run/output'
$control = Get-Content -LiteralPath (Join-Path $zeroDir 'input.json') -Raw -Encoding UTF8 | ConvertFrom-Json
Assert-OxygenValue $control.energy_nJ 0 'Null control energy'
$stress = Get-Content -LiteralPath (Join-Path $root 'examples/oxygen43-damage.json') -Raw -Encoding UTF8 | ConvertFrom-Json
$damageInput = Get-Content -LiteralPath (Join-Path $damageDir 'input.json') -Raw -Encoding UTF8 | ConvertFrom-Json
Assert-OxygenInput $damageInput $stress 'Edited survival'
$reference = Get-Content -LiteralPath (Join-Path $root 'examples/oxygen43-pesola.json') -Raw -Encoding UTF8 | ConvertFrom-Json
$preset = Get-Content -LiteralPath (Join-Path $pesolaDir 'input.json') -Raw -Encoding UTF8 | ConvertFrom-Json
Assert-OxygenValue $preset.bind_eV 1 'Pesola binding energy'
Assert-OxygenInput $preset $reference 'Pesola preset'
$states = 'before','dark','ideal','thermal','photo','both'
foreach ($case in 'example','zero','damage','pesola','refined') {
    $ui = Get-Content -LiteralPath (Join-Path $report "oxygen-$case-ui.json") -Raw -Encoding UTF8 | ConvertFrom-Json
    $source = if ($case -eq 'example') { $prefix+'metrics.csv' }
        elseif ($case -eq 'refined') { $finePrefix+'metrics.csv' }
        else { Join-Path $report "oxygen-$case-run/output/metrics.csv" }
    $metrics = @(Import-Csv -LiteralPath $source)
    if (($ui.state -join ',') -cne ($states -join ',') -or $metrics.Count -ne 6) { throw "Missing treatments in $case" }
    if ($case -eq 'damage' -and ($ui[5].removed_pct -ge 0 -or $ui[5].ppmN -ge 0 -or $ui[5].selective -ne 0)) {
        throw 'Excessive generation should reverse the apparent removal and the electron mobility gain'
    }
    foreach ($row in $ui) {
        $ref = $metrics | Where-Object state -eq $row.state
        foreach ($k in 'removed_pct','share_pct','peak_um','selective','delta_mV','ppmN','ppmP',
                'layerNppm','layerPppm','minNppm','maxNppm','positiveN_pct','wavePpmN','wavePpmP',
                'corePpmN','corePpmP','criticalScaleN','criticalScaleP','Vce_V','tauLocal_ns','muN','muP',
                'surface_K','target_K','Tmax_K','initialCount','targetCount','Nt_cm3','charged_cm3','VO',
                'oldVO','newVO','VO2','oldVO2','newVO2','created','O','O2i','annihilated','vo2StarIons_cm3') {
            # Labels are rounded to fit; the CSV chart below retains double precision.
            Assert-OxygenValue $row.$k $ref.$k "$case $($row.state) $k" 6e-5
        }
        if ($case -eq 'zero') {
            foreach ($k in 'removed_pct','ppmN','ppmP','delta_mV') {
                if ([Math]::Abs([double]$row.$k) -gt 1e-7) { throw "Spurious $k in the null control" }
            }
        }
        if ($case -eq 'refined') {
            foreach ($k in 'atomPpmN','atomPpmP','atomInitialN','atomInitialP','atomFinalN','atomFinalP','atomFixedON','atomFixedOP','atomSPpmN','atomSPpmP') {
                Assert-OxygenValue $row.$k $ref.$k "$case $($row.state) $k" 6e-5
            }
        }
    }
}

# Check all samples of every chart, including the reference subtraction,
# conversion from V to mV, layer zoom and exclusion of the emitter.
function Assert-OxygenChart([string]$Name, $Source, [string]$Axis, [string[]]$Series,
        [string]$Suffix='', [string]$Reference='', [switch]$Shift, [switch]$Full) {
    $png = Get-Item -LiteralPath (Join-Path $report "oxygen-$Name.png")
    if ($png.Length -lt 25000) { throw "Blank chart $Name" }
    $rows = @(Import-Csv -LiteralPath (Join-Path $report "oxygen-$Name.csv"))
    if ($rows.Count -lt 2 -or $rows.Count -gt $Source.Count -or ($Full -and $rows.Count -ne $Source.Count)) {
        throw "Unexpected number of samples in $Name"
    }
    $keys = @($Series | ForEach-Object { $_+$Suffix })
    $tail = if ($Shift) {'_mV'} else {$Suffix}
    if ($Reference) { $tail += '_minus_'+$Reference }
    $expectedKeys = @($Series | ForEach-Object { $_+$tail })
    if (($rows[0].PSObject.Properties.Name -join ',') -cne ((@($Axis)+$expectedKeys) -join ',')) {
        throw "Wrong series in $Name"
    }
    $start = [double]$rows[0].$Axis
    $offset = 0
    while ($offset -lt $Source.Count -and [Math]::Abs($start - [double]$Source[$offset].$Axis) -gt 1e-10) { $offset++ }
    if ($offset+$rows.Count -gt $Source.Count) { throw "Incorrect zoom in $Name" }
    for ($i=0; $i -lt $rows.Count; $i++) {
        $r = $rows[$i]
        $s = $Source[$i+$offset]
        Assert-OxygenValue $r.$Axis $s.$Axis "$Name axis $i"
        if ($Suffix -in 'Nppm','Pppm' -and [double]$r.$Axis -lt 1) { throw "Emitter included in $Name" }
        if ($Name -in 'layer','loss' -and [Math]::Abs([double]$r.$Axis - $example.center_um) -gt 0.500000001) {
            throw "Point outside target layer in $Name"
        }
        for ($j=0; $j -lt $keys.Count; $j++) {
            $key = $keys[$j]
            $outKey = $expectedKeys[$j]
            $value = [double]$s.$key
            if ($Reference) { $value -= [double]$s.($Reference+$Suffix) }
            if ($Shift) { $value *= 1000 }
            Assert-OxygenValue $r.$outKey $value "$Name $outKey $i" 1e-7
        }
    }
}
$depth = @(Import-Csv -LiteralPath ($prefix+'depth.csv'))
$fineDepth = @(Import-Csv -LiteralPath ($finePrefix+'depth.csv'))
$thermal = @(Import-Csv -LiteralPath ($prefix+'thermal.csv'))
$iv = @(Import-Csv -LiteralPath ($prefix+'iv.csv'))
$zero = @(Import-Csv -LiteralPath (Join-Path $zeroDir 'depth.csv'))
$damage = @(Import-Csv -LiteralPath (Join-Path $damageDir 'depth.csv'))
$pesola = @(Import-Csv -LiteralPath (Join-Path $pesolaDir 'depth.csv'))
$controls = 'dark','ideal','both'
$sources = 'thermal','photo','both'
Assert-OxygenChart removed $depth x_um $controls Removed
Assert-OxygenChart refined $fineDepth x_um $controls Removed
Assert-OxygenChart absolute $fineDepth x_um $controls newVO
Assert-OxygenChart nonlocal $fineDepth x_um $controls Removed
Assert-OxygenChart fine-heat $fineDepth x_um Tmax_K
Assert-OxygenChart dark $depth x_um $controls Removed dark
Assert-OxygenChart zero $zero x_um $controls Removed
Assert-OxygenChart damage $damage x_um $controls Removed
Assert-OxygenChart pesola $pesola x_um $controls Removed
Assert-OxygenChart heat $depth x_um Tmax_K
Assert-OxygenChart temperature $thermal time_ns axis_K,mean_K,surface_K
Assert-OxygenChart sources $depth x_um thermalFP,photoFP
Assert-OxygenChart created $depth x_um $sources created
Assert-OxygenChart new $depth x_um $sources newVO
foreach ($field in 'oldVO','VO','VO2','O','O2i','annihilated') {
    Assert-OxygenChart $field.ToLowerInvariant() $depth x_um $states $field -Full
}
Assert-OxygenChart electrons $depth x_um $controls Nppm
Assert-OxygenChart holes $depth x_um $controls Pppm
Assert-OxygenChart layer $depth x_um $controls Nppm
Assert-OxygenChart loss $depth x_um $sources Nppm ideal
Assert-OxygenChart iv $iv J_Acm2 $states _V -Full
Assert-OxygenChart shift $iv J_Acm2 $states _V before -Shift -Full
Assert-OxygenChart delta $iv J_Acm2 $sources _V ideal -Shift -Full
$series = @(Import-Csv -LiteralPath (Join-Path $root 'data/mesh44.csv'))
if (($series.refinement -join ',') -ne '1,2,3,4') { throw 'Incorrect embedded mesh levels' }
foreach ($point in $series) {
    $point | Add-Member -NotePropertyMembers @{limit_pct=50;low_um=7.5;high_um=8.5}
}
Assert-OxygenChart mesh $series refinement removed_pct,limit_pct -Full
Assert-OxygenChart location $series refinement peak_um,low_um,high_um -Full
Assert-OxygenChart share $series refinement share_pct,limit_pct -Full
Assert-OxygenChart mobility $series refinement atomPpmN,atomPpmP -Full
Assert-OxygenChart well $series refinement corePpmN,corePpmP -Full
Assert-OxygenChart voltage $series refinement delta_mV -Full
Assert-OxygenChart heating $series refinement peak_K -Full
$reason = Get-Content -LiteralPath (Join-Path $report 'oxygen-hot.txt') -Raw -Encoding UTF8
if ($reason -notmatch '1685' -or (Test-Path -LiteralPath (Join-Path $report 'oxygen-hot-run/output/iv.csv'))) {
    throw 'The overheated specimen must report an error and must not yield an IV curve'
}
Write-Output "Oxygen lab verified in $report"
