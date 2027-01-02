# Requires Windows, PowerShell 5.1+ and .NET Framework. Build from the repository root.
[CmdletBinding()]
param([string]$WixDir)
$ErrorActionPreference = 'Stop'
Set-StrictMode -Version Latest
$root = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
$work = Join-Path $root '.build\msi'
$out = Join-Path $root 'downloads'
New-Item -ItemType Directory -Force -Path $work,$out | Out-Null
if (!$WixDir) {
    $archive = Join-Path $work 'wix314-binaries.zip'
    $WixDir = Join-Path $work 'wix'
    $digest = '6AC824E1642D6F7277D0ED7EA09411A508F6116BA6FAE0AA5F2C7DAA2FF43D31'
    if (!(Test-Path -LiteralPath $archive)) {
        Invoke-WebRequest -UseBasicParsing -Uri 'https://github.com/wixtoolset/wix3/releases/download/wix3141rtm/wix314-binaries.zip' -OutFile $archive
    }
    if ((Get-FileHash -LiteralPath $archive).Hash -ne $digest) { throw 'WiX integrity check failed' }
    Expand-Archive -LiteralPath $archive -DestinationPath $WixDir -Force
}
$WixDir = (Resolve-Path -LiteralPath $WixDir).Path
$version = '2.24.0'
& (Join-Path $root 'desktop\build.ps1')
$msi = Join-Path $out "MOS-Studio-$version.msi"
# Per-user component identity follows the installed relative path.
function Get-ComponentId([string]$Relative) {
    $sha = [Security.Cryptography.SHA256]::Create()
    try { $bytes = $sha.ComputeHash([Text.Encoding]::UTF8.GetBytes('Morichill/MOS-Studio/'+$Relative.ToLowerInvariant())) }
    finally { $sha.Dispose() }
    $bytes[7] = ($bytes[7] -band 15) -bor 80
    $bytes[8] = ($bytes[8] -band 63) -bor 128
    return [Guid]::new([byte[]]$bytes[0..15])
}
$groups = [ordered]@{
    'INSTALLDIR' = @('MOS-Studio-2.html','MOS-Solve.cjs','MOS-Studio.exe')
    'DataDir' = @('data\rev23.json','data\wang-focus.csv','data\wang-limit.csv',
        'data\pair-control.csv','data\pair-depth.csv','data\pair-iv.csv','data\pair-delay.csv',
        'data\pair-focus.csv','data\pair-mesh.csv','data\pair-variants.csv',
        'data\rev24.json','data\front-axis.csv','data\front-time.csv','data\front-cycle.csv','data\front-cooling.csv',
        'data\front-delay.csv','data\front-variants.csv','data\split-delay.csv','data\split-variants.csv','data\split-bounds.csv',
        'data\rev25.json','data\kin-axis.csv','data\kin-base.csv','data\kin-compare.csv','data\kin-cycle.csv','data\kin-density.csv','data\kin-probe.csv','data\kin-time.csv','data\kin-transport.csv','data\kin-variants.csv','data\wang-grid.csv','data\wang-fine-grid.csv','data\wang-weak-grid.csv','data\causal-base.csv','data\causal-fine.csv','data\causal-control.csv','data\causal-weak.csv','data\causal-moderate.csv','data\surface-base.csv','data\surface-window.csv','data\surface-mesh.csv','data\surface-weak.csv','data\surface-dose.csv','data\surface-reference.csv',
        'data\full-base.csv','data\full-window.csv','data\full-mesh.csv','data\full-weak.csv','data\full-deep-weak.csv','data\full-adaptive.csv','data\radial30-strong.csv','data\radial30-delay.csv','data\radial30-weak.csv','data\radial30-linear.csv','data\radial30-phase.csv','data\radial30-entrance.csv','data\radial30-reference.csv','data\pupil31-linear.csv','data\pupil31-weak.csv','data\pupil31-positive.csv','data\pupil31-corrected.csv','data\pupil31-pupil.csv','data\pupil31-delay.csv','data\pupil31-delay-fine.csv','data\radiation32.csv','data\track32-front.csv','data\track32-rear.csv','data\ramo32-front.csv','data\ramo32-rear.csv','data\photo32.csv','data\tct32.csv','data\scan32.csv','data\oxide32.csv','data\emission32.csv','data\slab32.csv','data\photon32.csv','data\linear32.csv','data\strong32.csv','data\strong32-status.json','data\full-controls.csv','data\full-reference.csv')
    'DocsDir' = @('docs\Physics.pdf','docs\Tutorial.pdf','docs\Wang-2.13.pdf','docs\Wang-2.14.pdf','docs\Wang-2.15.pdf','docs\Wang-2.16.pdf','docs\MOS-2.17.pdf','docs\EMC-2.18.pdf','docs\Brief-2.18.pdf','docs\EMC-2.18.md','docs\EMC-2.19.pdf','docs\Brief-2.19.pdf','docs\EMC-2.19.md','docs\IGBT-2.20.pdf','docs\IGBT-2.20.md','docs\Gate-2.20.md','docs\Bulk-2.20.md')
    'ExamplesDir' = @(Get-ChildItem (Join-Path $root 'examples') -File | Where-Object Extension -In '.json','.csv' | Sort-Object Name | ForEach-Object {'examples\'+$_.Name})
    'LegacyDir' = @('legacy\MOS-Studio.html')
    'OldPdfDir' = @('legacy\output\pdf\MOS-study.pdf')
    'OldExamplesDir' = @(Get-ChildItem (Join-Path $root 'legacy\examples') -File -Filter '*.json' | Sort-Object Name | ForEach-Object {'legacy\examples\'+$_.Name})
}
$groups.DataDir += @(Get-ChildItem (Join-Path $root 'data') -Filter '*33*.csv' -File | Where-Object Name -Match '^(march|record|overlap|sites|memory|device)33' | Sort-Object Name | ForEach-Object {'data\'+$_.Name})
$groups.DataDir += @(Get-ChildItem (Join-Path $root 'data') -Filter '*34*.csv' -File | Where-Object Name -Match '^(layers|wang|exposure|history|nano|probe|kinetics|scatter|separation)34' | Sort-Object Name | ForEach-Object {'data\'+$_.Name})
$groups.DataDir += @(Get-ChildItem (Join-Path $root 'data') -Filter '*35.csv' -File | Sort-Object Name | ForEach-Object {'data\'+$_.Name})
$groups.DataDir += @(Get-ChildItem (Join-Path $root 'data') -Filter '*36.csv' -File | Sort-Object Name | ForEach-Object {'data\'+$_.Name})
$groups.DataDir += 'data\wang36-s4.csv'
$groups.DataDir += @(Get-ChildItem (Join-Path $root 'data') -Filter '*37.csv' -File | Sort-Object Name | ForEach-Object {'data\'+$_.Name})
$groups.DataDir += @(Get-ChildItem (Join-Path $root 'data') -Filter '*38.csv' -File | Sort-Object Name | ForEach-Object {'data\'+$_.Name})
$groups['EmcFiguresDir'] = @(Get-ChildItem (Join-Path $root 'docs/figures/v38') -File -Filter '*.png' | Sort-Object Name | ForEach-Object {'docs\figures\v38\'+$_.Name})
$groups.DataDir += @(Get-ChildItem (Join-Path $root 'data') -Filter '*39.csv' -File | Sort-Object Name | ForEach-Object {'data\'+$_.Name})
$groups.DataDir += @(Get-ChildItem (Join-Path $root 'data') -Filter '*40.csv' -File | Sort-Object Name | ForEach-Object {'data\'+$_.Name})
$groups.DataDir += @(Get-ChildItem (Join-Path $root 'data') -Filter 'igbt40-*.csv' -File | Sort-Object Name | ForEach-Object {'data\'+$_.Name})
$groups['ContactFiguresDir'] = @(Get-ChildItem (Join-Path $root 'docs/figures/v39') -File -Filter '*.png' | Sort-Object Name | ForEach-Object {'docs\figures\v39\'+$_.Name})
$groups['PowerFiguresDir'] = @(Get-ChildItem (Join-Path $root 'docs/figures/v40') -File -Filter '*.png' | Sort-Object Name | ForEach-Object {'docs\figures\v40\'+$_.Name})
$groups.DataDir += @(Get-ChildItem (Join-Path $root 'data') -File | Where-Object {
    $_.Name -like '*41.csv' -or $_.Name -like '*41-*.csv'
} | Sort-Object Name | ForEach-Object {'data\'+$_.Name})
$groups.DocsDir += @('docs\Passivation-2.21.md','docs\Passivation-2.21.pdf','docs\Anneal-2.21.md','docs\Transport-2.21.md')
$groups['AnnealFiguresDir'] = @(Get-ChildItem (Join-Path $root 'docs/figures/v41') -File -Filter '*.png' | Sort-Object Name | ForEach-Object {'docs\figures\v41\'+$_.Name})
if (!$groups.AnnealFiguresDir.Count) { throw 'No passivation figures in docs/figures/v41' }
$groups.DataDir += @(Get-ChildItem (Join-Path $root 'data') -File | Where-Object {
    $_.Name -like '*42.csv' -or $_.Name -like '*42-*.csv'
} | Sort-Object Name | ForEach-Object {'data\'+$_.Name})
$groups.DocsDir += @('docs\Compare-2.22.md','docs\Compare-2.22.pdf','docs\Centres-2.22.md','docs\Beams-2.22.md')
$groups['CompareFiguresDir'] = @(Get-ChildItem (Join-Path $root 'docs/figures/v42') -File -Filter '*.png' | Sort-Object Name | ForEach-Object {'docs\figures\v42\'+$_.Name})
if (!$groups.CompareFiguresDir.Count) { throw 'No comparison figures in docs/figures/v42' }
if ($groups.ExamplesDir -notcontains 'examples\compare42.json') { throw 'Missing comparison example' }
$groups.DataDir += @(Get-ChildItem (Join-Path $root 'data') -File | Where-Object {
    $_.Name -like '*43.csv' -or $_.Name -like 'oxygen43-*.csv'
} | Sort-Object Name | ForEach-Object {'data\'+$_.Name})
$groups.DocsDir += @('docs\Oxygen-2.23.md','docs\Oxygen-2.23.pdf','docs\Scatter-2.23.md','docs\Source-2.23.md','docs\Weak-2.23.md')
$groups['OxygenFiguresDir'] = @(Get-ChildItem (Join-Path $root 'docs/figures/v43') -File -Filter '*.png' | Sort-Object Name | ForEach-Object {'docs\figures\v43\'+$_.Name})
if (!$groups.OxygenFiguresDir.Count) { throw 'No oxygen figures in docs/figures/v43' }
if ($groups.ExamplesDir -notcontains 'examples\oxygen43.json') { throw 'Missing oxygen example' }
$groups.DataDir += @(Get-ChildItem (Join-Path $root 'data') -File | Where-Object {
    $_.Name -like '*44.csv' -or $_.Name -like 'oxygen44-*.csv'
} | Sort-Object Name | ForEach-Object {'data\'+$_.Name})
$groups.DocsDir += @('docs\Release-2.24.md','docs\Oxygen-2.24.md','docs\Oxygen-2.24.pdf',
    'docs\Atom-2.24.md','docs\Search-2.24.md')
$groups['MeshFiguresDir'] = @(Get-ChildItem (Join-Path $root 'docs/figures/v44') -File -Filter '*.png' | Sort-Object Name | ForEach-Object {'docs\figures\v44\'+$_.Name})
if (!$groups.MeshFiguresDir.Count) { throw 'No mesh figures in docs/figures/v44' }
if ($groups.ExamplesDir -notcontains 'examples\oxygen44.json') { throw 'Missing mesh example' }
$parts = @()
$refs = @()
foreach ($group in $groups.GetEnumerator()) {
    $parts += '<DirectoryRef Id="'+$group.Key+'">'
    foreach ($rel in $group.Value) {
        $guid = Get-ComponentId $rel
        $id = 'C'+$guid.ToString('N')
        $src = [Security.SecurityElement]::Escape((Resolve-Path -LiteralPath (Join-Path $root $rel)).Path)
        $parts += @"
<Component Id="$id" Guid="$guid">
<File Id="F$id" Source="$src" />
<RegistryValue Root="HKCU" Key="Software\Morichill\MOS Studio\Files" Name="$id" Value="$version" Type="string" KeyPath="yes"/>
</Component>
"@
        $refs += '<ComponentRef Id="'+$id+'"/>'
    }
    $parts += '</DirectoryRef>'
}
$xml = @"
<Wix xmlns="http://schemas.microsoft.com/wix/2006/wi">
<Product Id="855E6E1E-2A72-4661-AE17-2A795631AF4D" Name="MOS Studio" Language="1033" Version="$version" Manufacturer="Morichill" UpgradeCode="655D5984-F998-4350-850B-915D3DD964D7">
 <Package InstallerVersion="500" Compressed="yes" InstallScope="perUser" Description="MOS Studio $version - offline silicon simulator"/>
 <MajorUpgrade DowngradeErrorMessage="A newer MOS Studio is already installed."/>
 <MediaTemplate EmbedCab="yes" CompressionLevel="high"/>
 <Property Id="ARPNOMODIFY" Value="1"/>
 <Property Id="ARPURLINFOABOUT" Value="https://github.com/Morichill/MOS-Studio"/>
 <Directory Id="TARGETDIR" Name="SourceDir">
  <Directory Id="LocalAppDataFolder"><Directory Id="INSTALLDIR" Name="MOS Studio">
   <Directory Id="DataDir" Name="data"/>
   <Directory Id="DocsDir" Name="docs">
    <Directory Id="FiguresDir" Name="figures"><Directory Id="EmcFiguresDir" Name="v38"/><Directory Id="ContactFiguresDir" Name="v39"/><Directory Id="PowerFiguresDir" Name="v40"/><Directory Id="AnnealFiguresDir" Name="v41"/><Directory Id="CompareFiguresDir" Name="v42"/><Directory Id="OxygenFiguresDir" Name="v43"/><Directory Id="MeshFiguresDir" Name="v44"/></Directory>
   </Directory>
   <Directory Id="ExamplesDir" Name="examples"/>
   <Directory Id="LegacyDir" Name="legacy">
    <Directory Id="OldExamplesDir" Name="examples"/>
    <Directory Id="OldOutputDir" Name="output"><Directory Id="OldPdfDir" Name="pdf"/></Directory>
   </Directory>
  </Directory></Directory>
  <Directory Id="ProgramMenuFolder"><Directory Id="StudioMenu" Name="MOS Studio"/></Directory>
 </Directory>
 $parts
 <DirectoryRef Id="StudioMenu">
  <Component Id="Shortcuts" Guid="54AC08B0-02E1-48DF-8B1B-7745300FEC5A">
   <Shortcut Id="Launch" Name="MOS Studio" Target="[INSTALLDIR]MOS-Studio.exe" WorkingDirectory="INSTALLDIR"/>
   <Shortcut Id="MosLab" Name="MOS Studio - MOS 2D" Target="[INSTALLDIR]MOS-Studio.exe" Arguments="--mos" WorkingDirectory="INSTALLDIR"/>
   <Shortcut Id="MonteCarlo" Name="MOS Studio - EMC" Target="[INSTALLDIR]MOS-Studio.exe" Arguments="--emc" WorkingDirectory="INSTALLDIR"/>
   <Shortcut Id="IgbtLab" Name="MOS Studio - IGBT" Target="[INSTALLDIR]MOS-Studio.exe" Arguments="--igbt" WorkingDirectory="INSTALLDIR"/>
   <Shortcut Id="IgbtPaper" Name="MOS Studio - IGBT Report" Target="[DocsDir]IGBT-2.20.pdf" WorkingDirectory="INSTALLDIR"/>
   <Shortcut Id="AnnealLab" Name="MOS Studio - Passivation" Target="[INSTALLDIR]MOS-Studio.exe" Arguments="--anneal" WorkingDirectory="INSTALLDIR"/>
   <Shortcut Id="AnnealPaper" Name="MOS Studio - Passivation Report" Target="[DocsDir]Passivation-2.21.pdf" WorkingDirectory="INSTALLDIR"/>
   <Shortcut Id="CompareLab" Name="MOS Studio - Compare" Target="[INSTALLDIR]MOS-Studio.exe" Arguments="--compare" WorkingDirectory="INSTALLDIR"/>
   <Shortcut Id="ComparePaper" Name="MOS Studio - Compare Report" Target="[DocsDir]Compare-2.22.pdf" WorkingDirectory="INSTALLDIR"/>
   <Shortcut Id="OxygenLab" Name="MOS Studio - Oxygen" Target="[INSTALLDIR]MOS-Studio.exe" Arguments="--oxygen" WorkingDirectory="INSTALLDIR"/>
   <Shortcut Id="OxygenPaper" Name="MOS Studio - Oxygen Report" Target="[DocsDir]Oxygen-2.24.pdf" WorkingDirectory="INSTALLDIR"/>
   <Shortcut Id="EmcPhysics" Name="MOS Studio - EMC Report" Target="[DocsDir]EMC-2.19.pdf" WorkingDirectory="INSTALLDIR"/>
   <Shortcut Id="MosReport" Name="MOS Studio - MOS" Target="[DocsDir]MOS-2.17.pdf" WorkingDirectory="INSTALLDIR"/>
   <Shortcut Id="Wang" Name="MOS Studio - Wang" Target="[DocsDir]Wang-2.16.pdf" WorkingDirectory="INSTALLDIR"/>
   <Shortcut Id="Manual" Name="MOS Studio - Tutorial" Target="[DocsDir]Tutorial.pdf" WorkingDirectory="INSTALLDIR"/>
   <Shortcut Id="Report" Name="MOS Studio - Physics" Target="[DocsDir]Physics.pdf" WorkingDirectory="INSTALLDIR"/>
   <RemoveFolder Id="StudioMenu" On="uninstall"/>
   <RemoveFolder Id="RemoveOldPdfDir" Directory="OldPdfDir" On="uninstall"/>
   <RemoveFolder Id="RemoveOldOutputDir" Directory="OldOutputDir" On="uninstall"/>
   <RemoveFolder Id="RemoveOldExamplesDir" Directory="OldExamplesDir" On="uninstall"/>
   <RemoveFolder Id="RemoveLegacyDir" Directory="LegacyDir" On="uninstall"/>
   <RemoveFolder Id="RemoveDataDir" Directory="DataDir" On="uninstall"/>
   <RemoveFolder Id="RemoveContactFigures" Directory="ContactFiguresDir" On="uninstall"/>
   <RemoveFolder Id="RemovePowerFigures" Directory="PowerFiguresDir" On="uninstall"/>
   <RemoveFolder Id="RemoveAnnealFigures" Directory="AnnealFiguresDir" On="uninstall"/>
   <RemoveFolder Id="RemoveCompareFigures" Directory="CompareFiguresDir" On="uninstall"/>
   <RemoveFolder Id="RemoveOxygenFigures" Directory="OxygenFiguresDir" On="uninstall"/>
   <RemoveFolder Id="RemoveMeshFigures" Directory="MeshFiguresDir" On="uninstall"/>
   <RemoveFolder Id="RemoveEmcFigures" Directory="EmcFiguresDir" On="uninstall"/>
   <RemoveFolder Id="RemoveFigures" Directory="FiguresDir" On="uninstall"/>
   <RemoveFolder Id="RemoveDocsDir" Directory="DocsDir" On="uninstall"/>
   <RemoveFolder Id="RemoveExamplesDir" Directory="ExamplesDir" On="uninstall"/>
   <RemoveFolder Id="RemoveINSTALLDIR" Directory="INSTALLDIR" On="uninstall"/>
   <RegistryValue Root="HKCU" Key="Software\Morichill\MOS Studio" Name="Version" Value="$version" Type="string" KeyPath="yes"/>
  </Component>
 </DirectoryRef>
 <Feature Id="Studio" Title="MOS Studio" Level="1"><ComponentRef Id="Shortcuts"/>$refs</Feature>
</Product>
</Wix>
"@
$wxs = Join-Path $work 'studio.wxs'
$obj = Join-Path $work 'studio.wixobj'
Set-Content -LiteralPath $wxs -Value $xml -Encoding UTF8
& (Join-Path $WixDir 'candle.exe') -nologo -out $obj $wxs
if ($LASTEXITCODE) { throw 'WiX compiler failed' }
# ICE91 only discusses ALLUSERS=1. This package is exclusively per-user.
& (Join-Path $WixDir 'light.exe') -nologo -sice:ICE91 -spdb -out $msi $obj
if ($LASTEXITCODE) { throw 'WiX linker failed' }
# The portable package shares the MSI manifest, except the historical v1 files.
Add-Type -AssemblyName System.IO.Compression.FileSystem
$zip = Join-Path $out "MOS-Studio-$version-win.zip"
$items = @('README.md', 'data\README.md','docs\MOS-2.17.md','CONTRIBUTING.md','docs\Release-2.18.md','docs\Release-2.19.md','docs\Release-2.20.md')
$items += @('docs\Release-2.21.md','docs\Release-2.22.md','docs\Release-2.23.md')
foreach ($key in 'INSTALLDIR','ExamplesDir','DataDir','DocsDir','EmcFiguresDir','ContactFiguresDir','PowerFiguresDir','AnnealFiguresDir','CompareFiguresDir','OxygenFiguresDir','MeshFiguresDir') { $items += $groups[$key] }
foreach ($shot in 'depth','iv','memory','record') { $items += "docs\figures\v33\$shot.png" }
foreach ($shot in 'train','scatter','layer','delays') { $items += "docs\figures\v34\$shot.png" }
foreach ($shot in 'optics','screen','camera','pulse','gate') { $items += "docs\figures\v35\$shot.png" }
foreach ($shot in 'bands','lifetime','heating','suppression','s4') { $items += "docs\figures\v36\$shot.png" }
foreach ($shot in 'current','terminals','charge','transfer','pairs','potential','thermal','pmos','load','teng','retest','layers','superposition','density','fit','fca','borzdov','channel','dp','end-p') { $items += "docs\figures\v37\$shot.png" }
$tmp = "$zip.$([guid]::NewGuid()).tmp"
$archive = [IO.Compression.ZipFile]::Open($tmp, 'Create')
try {
    foreach ($rel in $items) {
        $entry = $archive.CreateEntry($rel.Replace('\','/'))
        $entry.LastWriteTime = [DateTimeOffset]::new(2000,1,1,0,0,0,[TimeSpan]::Zero)
        $stream = $entry.Open()
        try {
            $source = [IO.File]::OpenRead((Join-Path $root $rel))
            try { $source.CopyTo($stream) } finally { $source.Dispose() }
        } finally {
            $stream.Dispose()
        }
    }
} finally {
    $archive.Dispose()
}
Move-Item -LiteralPath $tmp -Destination $zip -Force
$lines = foreach ($artifact in $msi,$zip) {
    (Get-FileHash -LiteralPath $artifact).Hash.ToLowerInvariant()+'  '+[IO.Path]::GetFileName($artifact)
}
Set-Content -LiteralPath (Join-Path $out 'SHA256SUMS.txt') -Encoding ascii -Value $lines
Write-Output $lines
