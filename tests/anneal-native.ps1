[CmdletBinding()]
param([string]$ReportDir, [string]$Executable)
$ErrorActionPreference = 'Stop'
Set-StrictMode -Version 2
$root = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
if (!$Executable) { $Executable = Join-Path $root 'MOS-Studio.exe' }
if (!$ReportDir) { $ReportDir = Join-Path $root '.build/anneal-native' }

# Exercise the distributed pair, without any adjacent source files. A fresh
# directory permits repeated and concurrent runs and tests quoting on Windows.
$work = Join-Path $ReportDir ('Thermal treatment ' + [Guid]::NewGuid().ToString('N'))
New-Item -ItemType Directory -Path $work -Force | Out-Null
$work = (Resolve-Path $work).Path
$exe = Join-Path $work 'MOS-Studio.exe'
$report = Join-Path $work 'report'
Copy-Item -LiteralPath $Executable -Destination $exe
Copy-Item -LiteralPath (Join-Path $root 'MOS-Solve.cjs') -Destination $work
& $exe --verify-anneal $report | Out-Null
if ($LASTEXITCODE) {
    $failure = Join-Path $report 'error.txt'
    if (Test-Path -LiteralPath $failure) { throw (Get-Content -LiteralPath $failure -Raw -Encoding UTF8) }
    throw "Passivation lab verification failed with $LASTEXITCODE"
}

function Read-AnnealJson([string]$Path) {
    Get-Content -LiteralPath $Path -Raw -Encoding UTF8 | ConvertFrom-Json
}
function Assert-AnnealNumber($Actual, $Expected, [string]$Name, [double]$Tolerance=1e-10) {
    if ($null -eq $Actual -or $null -eq $Expected -or "$Actual" -eq '' -or "$Expected" -eq '') {
        throw "Missing number in $Name"
    }
    $a = [double]$Actual
    $b = [double]$Expected
    # A relative bound also catches accidentally displaying a weak signal as zero.
    if ([double]::IsInfinity($a) -or [double]::IsNaN($a) -or [double]::IsInfinity($b) -or [double]::IsNaN($b) -or
        [Math]::Abs($a - $b) -gt $Tolerance * [Math]::Max(1e-260, [Math]::Abs($b))) {
        throw "$Name differs ($a vs $b)"
    }
}
function Assert-AnnealSettings([string]$Name, [string]$Actual) {
    $before = Read-AnnealJson (Join-Path $root "examples/$Name.json")
    $after = Read-AnnealJson $Actual
    foreach ($k in $before.PSObject.Properties.Name) {
        if ($k -in 'mode','species','side','alphaMode') {
            if ($before.$k -cne $after.$k) { throw "Changed $Name.$k" }
        } else {
            Assert-AnnealNumber $after.$k $before.$k "$Name.$k"
        }
    }
}
function Assert-AnnealReadout([string]$Name, [string]$Prefix) {
    # Values parsed from the actual Windows labels, after decimal formatting.
    $ui = Read-AnnealJson (Join-Path $report "anneal-$Name-ui.json")
    $metrics = @(Import-Csv -LiteralPath ($Prefix+'metrics.csv'))
    $diagnostics = Import-Csv -LiteralPath ($Prefix+'diagnostics.csv')
    if ($ui.metrics.Count -ne 3 -or $metrics.Count -ne 3) { throw "Expected three states for $Name" }
    foreach ($row in $ui.metrics) {
        $ref = $metrics | Where-Object state -eq $row.state
        foreach ($k in 'Vce_V','Q_uCcm2','t10_ns','muN','muP','tauLocal_ns','Nt_cm3') {
            Assert-AnnealNumber $row.$k $ref.$k "$Name $($row.state) $k" 6e-5
        }
    }
    foreach ($k in 'Tmax_K','target_K','converted_pct','delta_mV','deltaN_pct','deltaP_pct','deltaFixedN_pct','deltaFixedP_pct') {
        Assert-AnnealNumber $ui.diagnostics.$k $diagnostics.$k "$Name $k" 6e-5
    }
}
function Assert-AnnealChart([string]$Name,[string]$File,[string]$Axis,[string]$Columns,[switch]$Window) {
    $image = Get-Item -LiteralPath (Join-Path $report "anneal-$Name.png")
    if ($image.Length -lt 25000) { throw "Missing plot for $Name" }
    $rows = @(Import-Csv -LiteralPath (Join-Path $report "anneal-$Name.csv"))
    $source = @(Import-Csv -LiteralPath $File)
    if ($rows.Count -lt 2 -or $rows.Count -gt $source.Count -or (!$Window -and $rows.Count -ne $source.Count)) {
        throw "Incorrect row count for $Name"
    }
    # A zoom is a contiguous slice on the native mesh, with no interpolation.
    $offset = 0
    $axisOut = $Axis
    $factor = 1.0
    if ($Axis -eq 'time_ns' -and 'time_ps' -in $rows[0].PSObject.Properties.Name) {
        $axisOut = 'time_ps'
        $factor = 1000.0
    }
    if ($Window) {
        $first = [double]$rows[0].$axisOut / $factor
        while ($offset -lt $source.Count -and [Math]::Abs([double]$source[$offset].$Axis-$first) -gt
               1e-10*[Math]::Max(1e-260,[Math]::Abs($first))) { $offset++ }
        if ($offset+$rows.Count -gt $source.Count) { throw "Invalid zoom on $Name" }
    }
    $keys = $Columns.Split(' ')
    for ($i=0; $i -lt $rows.Count; $i++) {
        $r = $rows[$i]
        $s = $source[$i+$offset]
        if ($Name -eq 'tail') {
            Assert-AnnealNumber $r.time_us ([double]$s.time_ns/1000) "$Name time $i"
            foreach ($k in $keys) {
                $pct = $k + '_pct'
                Assert-AnnealNumber $r.$pct (100*[double]$s.$k) "$Name $k $i"
            }
        } else {
            Assert-AnnealNumber $r.$axisOut ([double]$s.$Axis * $factor) "$Name axis $i"
            if ($Name -eq 'shift') {
                $shift = 1000*([double]$s.after_V-[double]$s.before_V)
                Assert-AnnealNumber $r.delta_mV $shift "$Name at $i" 1e-7
            } else {
                foreach ($k in $keys) { Assert-AnnealNumber $r.$k $s.$k "$Name $k $i" }
            }
        }
    }
}

foreach ($example in 'passivate41','divacancy41','pulse41','infrared41') {
    Assert-AnnealSettings $example (Join-Path $report "anneal-$example.json")
    Assert-AnnealReadout $example (Join-Path $root "data/$example-")
}
$vo = Join-Path $root 'data/passivate41-'
$vacancy = Join-Path $root 'data/divacancy41-'
$pulse = Join-Path $root 'data/pulse41-'
$ir = Join-Path $root 'data/infrared41-'
Assert-AnnealChart vo ($vo+'kinetics.csv') time_s 'parent_cm3 product_cm3'
Assert-AnnealChart active ($vo+'depth.csv') x_um 'initial_cm3 active_cm3' -Window
Assert-AnnealChart mobility ($vo+'depth.csv') x_um 'deltaN_pct deltaP_pct' -Window
Assert-AnnealChart fixed ($vo+'depth.csv') x_um 'deltaFixedN_pct deltaFixedP_pct' -Window
Assert-AnnealChart charged ($vo+'depth.csv') x_um 'beforeZ2_cm3 afterZ2_cm3' -Window
Assert-AnnealChart lifetime ($vo+'depth.csv') x_um 'beforeTau_ns afterTau_ns' -Window
Assert-AnnealChart iv ($vo+'iv.csv') J_Acm2 'clean_V before_V after_V'
Assert-AnnealChart shift ($vo+'iv.csv') J_Acm2 'delta_mV'
Assert-AnnealChart tail ($vo+'tail.csv') time_ns 'clean before after'
Assert-AnnealChart divacancy ($vacancy+'depth.csv') x_um 'parent_cm3 product_cm3' -Window
Assert-AnnealChart fraction ($vacancy+'depth.csv') x_um 'converted_pct' -Window
Assert-AnnealChart plasma ($vacancy+'depth.csv') x_um 'cleanHoles beforeHoles afterHoles'
Assert-AnnealChart pulse ($pulse+'thermal.csv') time_ns 'axis_K mean_K surface_K' -Window
Assert-AnnealChart heat ($pulse+'depth.csv') x_um 'Tmax_K' -Window
Assert-AnnealChart electrons ($pulse+'depth.csv') x_um 'cleanN beforeN afterN' -Window
Assert-AnnealChart holes ($pulse+'depth.csv') x_um 'cleanP beforeP afterP' -Window
Assert-AnnealChart infrared ($ir+'kinetics.csv') pulse 'converted_pct'
Assert-AnnealChart created ($ir+'depth.csv') x_um 'created_cm3' -Window

foreach ($case in 'hydrogen','zero','laser','optics') {
    $out = Join-Path $report "anneal-$case-run/output"
    Assert-AnnealReadout $case ($out+[IO.Path]::DirectorySeparatorChar)
    $p = Read-AnnealJson (Join-Path $out 'input.json')
    if ($case -eq 'hydrogen') {
        Assert-AnnealNumber $p.hydrogen_cm3 1e16 'Hydrogen density'
        Assert-AnnealChart hydrogen (Join-Path $out 'kinetics.csv') time_s 'parent_cm3 product_cm3 hydrogenated_cm3'
    } elseif ($case -eq 'zero') {
        Assert-AnnealNumber $p.density_cm3 0 'Initial density'
        $control = Import-Csv -LiteralPath (Join-Path $out 'diagnostics.csv')
        foreach ($k in 'delta_mV','deltaN_pct','deltaP_pct') { Assert-AnnealNumber $control.$k 0 "Null control $k" }
        Assert-AnnealChart zero (Join-Path $out 'depth.csv') x_um 'deltaN_pct deltaP_pct' -Window
    } elseif ($case -eq 'optics') {
        if ($p.alphaMode -ne 'thermal') { throw 'Expected temperature-dependent absorption' }
        Assert-AnnealNumber $p.fca_cm2 1e-18 'Free-carrier absorption cross section'
        Assert-AnnealNumber $p.wavelength_nm 808 'Wavelength'
        Assert-AnnealNumber $p.energy_nJ 4000 'Incident energy'
        $summary = Read-AnnealJson (Join-Path $out 'summary.json')
        if ('FCA' -notin $summary.flags -or 'THERMAL_OPTICS' -notin $summary.flags) {
            throw 'The optical controls were not applied by the solver'
        }
        Assert-AnnealChart optics (Join-Path $out 'thermal.csv') time_ns 'axis_K mean_K surface_K' -Window
    } else {
        Assert-AnnealSettings 'infrared41' (Join-Path $out 'input.json')
        Assert-AnnealChart laser (Join-Path $out 'thermal.csv') time_ns 'axis_K mean_K surface_K' -Window
    }
}
$reason = Get-Content -LiteralPath (Join-Path $report 'anneal-overheat.txt') -Raw -Encoding UTF8
if ([string]::IsNullOrWhiteSpace($reason) -or (Test-Path -LiteralPath (Join-Path $report 'anneal-overheat-run/output/iv.csv'))) {
    throw 'The overheated specimen must report an error and must not yield an IV curve'
}
Write-Output "Passivation lab verified in $report"
