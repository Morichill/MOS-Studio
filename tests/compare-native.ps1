[CmdletBinding()]
param([string]$ReportDir, [string]$Executable)
$ErrorActionPreference='Stop'
Set-StrictMode -Version 2
$root = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
if (!$Executable) { $Executable = Join-Path $root 'MOS-Studio.exe' }
if (!$ReportDir) { $ReportDir = Join-Path $root '.build/compare-native' }

# Exercise a distribution with only the executable and the local CLI. Spaces
# in the directory are intentional. Never overwrite another run.
$work = Join-Path $ReportDir ('Beam comparison ' + [Guid]::NewGuid().ToString('N'))
New-Item -ItemType Directory -Path $work -Force | Out-Null
$work = (Resolve-Path $work).Path
$report = Join-Path $work 'report'
$exe = Join-Path $work 'MOS-Studio.exe'
Copy-Item -LiteralPath $Executable -Destination $exe
Copy-Item -LiteralPath (Join-Path $root 'MOS-Solve.cjs') -Destination $work
& $exe --verify-compare $report | Out-Null
if ($LASTEXITCODE) {
    $errorPath = Join-Path $report 'error.txt'
    if (Test-Path -LiteralPath $errorPath) { throw (Get-Content -LiteralPath $errorPath -Raw -Encoding UTF8) }
    throw "Comparison lab verification failed with $LASTEXITCODE"
}

function Read-ComparisonJson([string]$Path) {
    Get-Content -LiteralPath $Path -Raw -Encoding UTF8 | ConvertFrom-Json
}
function Assert-ComparisonNumber($Actual,$Expected,[string]$Name,[double]$Tolerance=1e-10) {
    if ($null -eq $Actual -or $null -eq $Expected -or "$Actual" -eq '' -or "$Expected" -eq '') {
        throw "Missing number in $Name"
    }
    $a = [double]$Actual
    $b = [double]$Expected
    if ([double]::IsInfinity($a) -or [double]::IsNaN($a) -or [double]::IsInfinity($b) -or [double]::IsNaN($b) -or
        [Math]::Abs($a - $b) -gt $Tolerance * [Math]::Max(1e-260, [Math]::Abs($b))) {
        throw "$Name differs ($a vs $b)"
    }
}

$example = Read-ComparisonJson (Join-Path $root 'examples/compare42.json')
$actual = Read-ComparisonJson (Join-Path $report 'compare-input.json')
foreach ($key in $example.PSObject.Properties.Name) {
    if ($key -in 'hMode','alphaMode','propagation') {
        if ($actual.$key -cne $example.$key) { throw "Changed $key" }
    } else {
        Assert-ComparisonNumber $actual.$key $example.$key $key
    }
}
$prefix = Join-Path $root 'data/compare42-'
$zeroDir = Join-Path $report 'compare-zero-run/output'
$control = Read-ComparisonJson (Join-Path $zeroDir 'input.json')
foreach ($key in 'energy_nJ','electron_cm2','proton_cm2','hydrogen_cm3') {
    Assert-ComparisonNumber $control.$key 0 "Null control $key"
}
if ($control.hMode -ne 'none') { throw 'Unrequested hydrogen input' }
foreach ($case in 'example','zero') {
    # Windows PowerShell returns a top-level JSON array as one pipeline
    # object, whereas newer PowerShell enumerates it.
    $ui = Read-ComparisonJson (Join-Path $report "compare-$case-ui.json")
    $source = if ($case -eq 'example') { $prefix+'metrics.csv' } else { Join-Path $zeroDir 'metrics.csv' }
    $metrics = @(Import-Csv -LiteralPath $source)
    $microscopic = @(Import-Csv -LiteralPath ($source -replace 'metrics\.csv$','micro.csv'))
    if ($ui.Count -ne 7 -or $metrics.Count -ne 7) { throw "Expected seven treatment histories for $case" }
    foreach ($row in $ui) {
        $ref = $metrics | Where-Object state -eq $row.state
        foreach ($k in 'removed_pct','share_pct','peak_um','selective','delta_mV','ppmN','ppmP',
                'layerNppm','layerPppm','minNppm','maxNppm','positiveN_pct',
                'Vce_V','Q_uCcm2','tauLocal_ns','muN','muP','target_K','Tmax_K','initialCount','targetCount','emitterCount') {
            Assert-ComparisonNumber $row.$k $ref.$k "$case $($row.state) $k" 6e-5
        }
        $microRow = $microscopic | Where-Object state -eq $row.state
        foreach ($k in 'wavePpmN','wavePpmP','contactPpmN','contactPpmP') {
            Assert-ComparisonNumber $row.$k $microRow.$k "$case $($row.state) $k" 6e-5
        }
        Assert-ComparisonNumber $row.waveExtrapolated ([int][bool]::Parse($microRow.waveExtrapolated)) "$case extrapolation"
        if ($case -eq 'zero') {
            foreach ($k in 'removed_pct','ppmN','ppmP','delta_mV') {
                if ([Math]::Abs([double]$row.$k) -gt 1e-7) { throw "Spurious $k in the null control" }
            }
        }
    }
}

# Check every displayed sample against the source CSV, including a zoomed
# interval, dark subtraction, and conversion of voltage differences to mV.
function Assert-ComparisonChart([string]$Name,$Data,[string]$Axis,[string]$Columns,
                                [string]$Subtract='', [switch]$Shift, [switch]$Full) {
    $image = Get-Item -LiteralPath (Join-Path $report "compare-$Name.png")
    if ($image.Length -lt 25000) { throw "Blank chart $Name" }
    $rows = @(Import-Csv -LiteralPath (Join-Path $report "compare-$Name.csv"))
    if ($rows.Count -lt 2 -or $rows.Count -gt $Data.Count -or ($Full -and $rows.Count -ne $Data.Count)) {
        throw "Incorrect row count for $Name"
    }
    $keys = $Columns.Split(' ')
    $outputKeys = @()
    foreach ($key in $keys) {
        $output = if ($Shift) { $key -replace '_V$','_mV' } else { $key }
        if ($Subtract) { $output += '_minus_'+($Subtract -replace '_V$|Removed$|Nppm$|Pppm$','') }
        $outputKeys += $output
    }
    $expectedHeader = (@($Axis) + $outputKeys) -join ','
    if (($rows[0].PSObject.Properties.Name -join ',') -cne $expectedHeader) { throw "Wrong series in $Name" }
    $offset=0
    $start=[double]$rows[0].$Axis
    while ($offset -lt $Data.Count -and [Math]::Abs($start - [double]$Data[$offset].$Axis) -gt
        1e-10*[Math]::Max(1e-260,[Math]::Abs($start))) { $offset++ }
    if ($offset+$rows.Count -gt $Data.Count) { throw "Invalid zoom on $Name" }
    for ($i=0; $i -lt $rows.Count; $i++) {
        $r=$rows[$i]
        $s=$Data[$i+$offset]
        Assert-ComparisonNumber $r.$Axis $s.$Axis "$Name axis $i"
        for ($j=0; $j -lt $keys.Count; $j++) {
            $inputKey=$keys[$j]
            $outputKey=$outputKeys[$j]
            $expected=[double]$s.$inputKey
            if ($Subtract) { $expected -= [double]$s.$Subtract }
            if ($Shift) { $expected *= 1000 }
            Assert-ComparisonNumber $r.$outputKey $expected "$Name $outputKey $i" 1e-7
        }
    }
}
$depth = @(Import-Csv -LiteralPath ($prefix+'depth.csv'))
$thermal = @(Import-Csv -LiteralPath ($prefix+'thermal.csv'))
$iv = @(Import-Csv -LiteralPath ($prefix+'iv.csv'))
$zero = @(Import-Csv -LiteralPath (Join-Path $zeroDir 'depth.csv'))
Assert-ComparisonChart removed $depth x_um 'darkRemoved laserRemoved electronRemoved protonRemoved'
Assert-ComparisonChart zero $zero x_um 'darkRemoved laserRemoved electronRemoved protonRemoved'
Assert-ComparisonChart heat $depth x_um 'Tmax_K'
Assert-ComparisonChart temperature $thermal time_ns 'axis_K mean_K surface_K'
Assert-ComparisonChart damage $depth x_um 'eDamage_cm3 pDamage_cm3'
Assert-ComparisonChart dose $depth x_um 'laserDose_Jcm3 eDose_Jcm3 pDose_Jcm3'
Assert-ComparisonChart hydrogen $depth x_um 'H0_cm3 implant_cm3'
Assert-ComparisonChart active $depth x_um 'darkActive laserActive protonActive pLaserActive'
Assert-ComparisonChart dark $depth x_um 'darkRemoved electronRemoved protonRemoved' darkRemoved
Assert-ComparisonChart electrons $depth x_um 'darkNppm laserNppm protonNppm pLaserNppm'
Assert-ComparisonChart holes $depth x_um 'darkPppm laserPppm protonPppm pLaserPppm'
Assert-ComparisonChart layer $depth x_um 'darkNppm laserNppm protonNppm pLaserNppm'
$layer = @(Import-Csv -LiteralPath (Join-Path $report 'compare-layer.csv'))
if ([double]$layer[0].x_um -lt $example.center_um-0.5 -or [double]$layer[-1].x_um -gt $example.center_um+0.5) {
    throw 'Layer zoom includes points outside the target interval'
}
foreach ($key in 'electrons','holes') {
    $bulk = @(Import-Csv -LiteralPath (Join-Path $report "compare-$key.csv"))
    if ([double]$bulk[0].x_um -lt 1) { throw 'The emitter must not have a fictitious mobility profile' }
}
$voltages='before_V dark_V laser_V electron_V proton_V eLaser_V pLaser_V'
Assert-ComparisonChart iv $iv J_Acm2 $voltages -Full
Assert-ComparisonChart shift $iv J_Acm2 $voltages before_V -Shift -Full
Assert-ComparisonChart delta $iv J_Acm2 'dark_V laser_V eLaser_V pLaser_V' dark_V -Shift -Full
foreach ($key in 'VO','VOH','VOH2','VO2','H') {
    Assert-ComparisonChart $key.ToLowerInvariant() $depth x_um "dark$key laser$key eLaser$key pLaser$key" -Full
}
$reason = Get-Content -LiteralPath (Join-Path $report 'compare-hot.txt') -Raw -Encoding UTF8
if ([string]::IsNullOrWhiteSpace($reason) -or (Test-Path -LiteralPath (Join-Path $report 'compare-hot-run/output/iv.csv'))) {
    throw 'The overheated specimen must report an error and must not yield an IV curve'
}
Write-Output "Beam comparison verified in $report"
