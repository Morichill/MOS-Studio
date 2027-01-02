[CmdletBinding()]
param([string]$Tables, [string]$Output)
$ErrorActionPreference = 'Stop'
$root = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
if (!$Tables) { $Tables = Join-Path $root 'data' }
if (!$Output) { $Output = Join-Path $root 'MOS-Studio.exe' }
$compiler = Join-Path $env:SystemRoot 'Microsoft.NET\Framework64\v4.0.30319\csc.exe'
$axis = Join-Path $Tables 'march33-axis.csv'
$runs = Join-Path $Tables 'march33.csv'
$density = Join-Path $Tables 'overlap33-joint.csv'
$high = Join-Path $Tables 'overlap33-joint-700.csv'
$device = Join-Path $Tables 'device33.csv'
$source = Join-Path $PSScriptRoot 'Studio.cs'
$extra = Join-Path $PSScriptRoot 'Incubation.cs'
$exposure = Join-Path $Tables 'exposure34.csv'
$layers = Join-Path $Tables 'layers34.csv'
$obs = Join-Path $Tables 'wang34-observations.csv'
$plasma = Join-Path $PSScriptRoot 'Plasma.cs'
$optics = Join-Path $Tables 'optics35.csv'
$lines = Join-Path $Tables 'line35.csv'
$dense = Join-Path $Tables 'dense35.csv'
$newLayers = Join-Path $Tables 'layers35.csv'
$bands = Join-Path $Tables 'bands36.csv'
$bandRuns = Join-Path $Tables 'runs36.csv'
$bandDepth = Join-Path $Tables 'layers36.csv'
$curve = Join-Path $Tables 's4curve36.csv'
$scores = Join-Path $Tables 's4fit36.csv'
$lab = Join-Path $PSScriptRoot 'MosLab.cs'
$fit = Join-Path $PSScriptRoot 'MosFit.cs'
$editor = Join-Path $PSScriptRoot 'MosInput.cs'
$plot = Join-Path $PSScriptRoot 'MosPlot.cs'
$resources = @('metrics','trace','fields','output','transfer','post','comparison') | ForEach-Object { "/resource:$(Join-Path $Tables ($_.ToString()+'37.csv')),$($_)37" }
$emc = Join-Path $PSScriptRoot 'EmcLab.cs'
$emcInput = Join-Path $PSScriptRoot 'EmcInput.cs'
$power = Join-Path $PSScriptRoot 'PowerLab.cs'
$anneal = Join-Path $PSScriptRoot 'PassivationLab.cs'
$treatment = Join-Path $PSScriptRoot 'TreatmentLab.cs'
$oxygen = Join-Path $PSScriptRoot 'OxygenLab.cs'
$mesh = Join-Path $PSScriptRoot 'OxygenMesh.cs'
$resources += "/resource:$(Join-Path $Tables 'mesh44.csv'),oxygen44-mesh"
$resources += "/resource:$(Join-Path $root 'examples/oxygen44-hot.json'),oxygen44hotjson"
foreach ($example in 'oxygen43','oxygen44','oxygen44-axis') {
    $resources += "/resource:$(Join-Path $root ('examples/'+$example+'.json')),$($example)json"
    foreach ($table in 'metrics','depth','iv','thermal') {
        $id = "$example-$table"
        $resources += "/resource:$(Join-Path $Tables ($id+'.csv')),$id"
    }
}
$compare = Join-Path $PSScriptRoot 'CompareLab.cs'
$resources += "/resource:$(Join-Path $root 'examples/compare42.json'),compare42json"
foreach ($table in 'metrics','depth','iv','thermal','micro') {
    $id = "compare42-$table"
    $resources += "/resource:$(Join-Path $Tables ($id+'.csv')),$id"
}
foreach ($example in 'passivate41','divacancy41','pulse41','infrared41') {
    $resources += "/resource:$(Join-Path $root ('examples/'+$example+'.json')),$($example)json"
    foreach ($table in 'metrics','depth','thermal','kinetics','iv','tail','diagnostics') {
        $id = "$example-$table"
        $resources += "/resource:$(Join-Path $Tables ($id+'.csv')),$id"
    }
}
$resources += @('metrics','iv','depth','tail','channel','mechanisms') | ForEach-Object { "/resource:$(Join-Path $Tables ('igbt40-'+$_+'.csv')),igbt40-$_" }
$resources += @('igbt','channel','joint','laser') | ForEach-Object { "/resource:$(Join-Path $root ('examples/'+$_+'40.json')),$($_)40json" }
$resources += @('teng','transients','peaks','borzdov','gate','long','bounds','convergence',
    'mechanisms','partition','steps','weak') | ForEach-Object { "/resource:$(Join-Path $Tables ($_.ToString()+'38.csv')),$($_)38" }
$resources += @('uncertainty','window','contacts','shape','decayFit','decaySeries') | ForEach-Object { "/resource:$(Join-Path $Tables ($_.ToString()+'39.csv')),$($_)39" }
$resources += @('teng','borzdov','relax') | ForEach-Object { "/resource:$(Join-Path $root ('examples/'+$_.ToString()+'38.json')),$($_)38json" }
& $compiler /nologo /target:winexe /optimize+ /codepage:65001 /warnaserror+ "/out:$Output" "/resource:$axis,depth" "/resource:$runs,runs" "/resource:$density,density" "/resource:$high,high" "/resource:$device,iv" "/resource:$exposure,exposure" "/resource:$layers,layers" "/resource:$obs,observations" "/resource:$optics,optics" "/resource:$lines,line35" "/resource:$dense,dense" "/resource:$newLayers,denseLayers" "/resource:$bands,bands36" "/resource:$curve,s4curve" "/resource:$scores,s4fit" "/resource:$bandRuns,runs36" "/resource:$bandDepth,depth36" /reference:System.Drawing.dll /reference:System.Windows.Forms.dll /reference:System.Web.Extensions.dll $resources $source $extra $plasma $plot $lab $editor $fit $emc $emcInput $power $anneal $treatment $compare $oxygen $mesh
if ($LASTEXITCODE) {throw "Windows application build failed"}
