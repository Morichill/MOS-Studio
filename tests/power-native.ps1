[CmdletBinding()]
param([string]$ReportDir, [string]$Executable)
$ErrorActionPreference = 'Stop'
Set-StrictMode -Version 2
$root = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
if (!$Executable) { $Executable = Join-Path $root 'MOS-Studio.exe' }
if (!$ReportDir) { $ReportDir = Join-Path $root '.build/power-native' }

# Copy the distribution to a clean directory, including a space in its name.
# Every solver invocation and screenshot must remain inside this run.
$work = Join-Path $ReportDir ('IGBT ' + [Guid]::NewGuid().ToString('N'))
New-Item -ItemType Directory -Path $work -Force | Out-Null
$work = (Resolve-Path $work).Path
$exe = Join-Path $work 'MOS-Studio.exe'
$report = Join-Path $work 'report'
Copy-Item -LiteralPath $Executable -Destination $exe
Copy-Item -LiteralPath (Join-Path $root 'MOS-Solve.cjs') -Destination $work
& $exe --verify-igbt $report | Out-Null
if ($LASTEXITCODE) {
    $failure = Join-Path $report 'error.txt'
    if (Test-Path -LiteralPath $failure) { throw (Get-Content -LiteralPath $failure -Raw -Encoding UTF8) }
    throw "Desktop IGBT verification failed with $LASTEXITCODE"
}
function Read-PowerJson([string]$Path) {
    Get-Content -LiteralPath $Path -Raw -Encoding UTF8 | ConvertFrom-Json
}
function Assert-PowerNumber($Actual, $Expected, [string]$Label) {
    if ($null -eq $Actual -or $null -eq $Expected -or "$Actual" -eq '' -or "$Expected" -eq '') {
        throw "Missing number in $Label"
    }
    $a = [double]$Actual
    $b = [double]$Expected
    if ([double]::IsInfinity($a) -or [double]::IsNaN($a) -or
        [Math]::Abs($a - $b) -gt 1e-10 * [Math]::Max(1e-25, [Math]::Abs($b))) {
        throw "$Label differs ($a vs $b)"
    }
}
function Assert-PowerInput([string]$Name,[string]$Path) {
    $actual = Read-PowerJson $Path
    $expected = Read-PowerJson (Join-Path $root "examples/${Name}40.json")
    foreach ($field in $expected.PSObject.Properties.Name) {
        if ($field -in 'mode','side') {
            if ($actual.$field -cne $expected.$field) { throw "$Name changed $field" }
        } else {
            Assert-PowerNumber $actual.$field $expected.$field "$Name.$field"
        }
    }
}
foreach ($key in 'base','holes-mobility','channel','channel-profile','profile','holes','iv','shift','tail','laser','joint') {
    $image = Get-Item -LiteralPath (Join-Path $report "igbt-$key.png")
    if ($image.Length -lt 25000) { throw "Empty image for $key" }
    $data = Get-Content -LiteralPath (Join-Path $report "igbt-$key.csv") -Raw
    if ($data -match 'NaN|Infinity|undefined' -or ($data.Trim() -split '\r?\n').Length -lt 3) {
        throw "Invalid table for $key"
    }
}
Assert-PowerInput 'igbt' (Join-Path $report 'igbt-input.json')
$iv = Import-Csv -LiteralPath (Join-Path $report 'igbt-iv.csv')
$shift = Import-Csv -LiteralPath (Join-Path $report 'igbt-shift.csv')
$original = Import-Csv -LiteralPath (Join-Path $root 'data/igbt40-iv.csv')
if ($iv.Count -ne $original.Count -or $iv.Count -ne $shift.Count) { throw 'IV point count changed' }
for ($i=0; $i -lt $iv.Count; $i++) {
    Assert-PowerNumber $iv[$i].J_Acm2 $original[$i].J_Acm2 "J at $i"
    foreach ($state in 'reference','damage','combined') {
        $v = $state + '_V'
        $mv = $state + '_mV'
        Assert-PowerNumber $iv[$i].$v $original[$i].$v "$v at $i"
        $expected = 1000 * ([double]$iv[$i].$v - [double]$iv[$i].reference_V)
        Assert-PowerNumber $shift[$i].$mv $expected "$mv at $i"
    }
}
foreach ($preset in 'channel','laser','joint') {
    $out = Join-Path $report "igbt-$preset-run/output"
    Assert-PowerInput $preset (Join-Path $out 'input.json')
    $summary = Read-PowerJson (Join-Path $out 'summary.json')
    if ($summary.metrics.Count -ne 3 -or 'NO_BREAKDOWN' -notin $summary.flags) { throw "Invalid $preset summary" }
    if ($preset -eq 'laser' -and 'DOSE_UNCALIBRATED' -notin $summary.flags) { throw 'Missing dose caveat' }
    if ($preset -ne 'laser' -and $summary.metrics[2].muChannel -le $summary.metrics[0].muChannel) {
        throw 'Channel recovery scenario did not reach the interface'
    }
}
$joint = Import-Csv -LiteralPath (Join-Path $report 'igbt-joint.csv')
$mechanisms = Import-Csv -LiteralPath (Join-Path $report 'igbt-joint-run/output/mechanisms.csv')
$baseline = $mechanisms | Where-Object state -eq reference
if ($joint.Count -ne 7) { throw 'Incomplete mechanism comparison' }
foreach ($row in $joint) {
    $state = $mechanisms | Where-Object state -eq $row.state
    $delta = 1000 * ([double]$state.Vce_V - [double]$baseline.Vce_V)
    Assert-PowerNumber $row.deltaV_mV $delta $row.state
    foreach ($k in 'Q_uCcm2','muChannel','muFixedN','muFixedP') {
        $pct = $k + '_pct'
        Assert-PowerNumber $row.$pct (100 * ([double]$state.$k / [double]$baseline.$k - 1)) "$k $($row.state)"
    }
}
Write-Output "IGBT desktop verified in $report"
