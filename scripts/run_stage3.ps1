param(
    [Parameter(Mandatory)]
    [ValidatePattern('^stage3[A-Za-z0-9_-]*$')]
    [string] $Run,
    [ValidateSet("Cache","Online")][string]$Source="Cache",
    [string]$Cache
)
$ErrorActionPreference = 'Stop'
$project = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '..')).Path
$projectPython = $env:CHEN_PYTHON
$projectR = $env:CHEN_RSCRIPT
$target = Join-Path $project "results/replication/$Run"
$targets = @($target, (Join-Path $project "results/sensitivity/$Run"), (Join-Path $project "reports/$Run"))
foreach ($destination in $targets) {
    if (Test-Path -LiteralPath $destination) { throw "请选择尚未使用的运行名。现有路径为 $destination" }
}
Remove-Item Env:LC_ALL,Env:LC_CTYPE,Env:LANG,Env:CHEN_STAGE3_PREVIEW -ErrorAction SilentlyContinue
$env:PYTHONIOENCODING = 'utf-8'

function Invoke-Stage3 {
    param([string] $Executable, [string[]] $Arguments, [string] $LogTag)
    $log = Join-Path $project "logs/${Run}_$LogTag.log"
    if (Test-Path -LiteralPath $log) { throw "日志已存在 $log" }
    & $Executable @Arguments 2>&1 | Tee-Object -FilePath $log
    if ($LASTEXITCODE -ne 0) { throw "运行 $LogTag 失败。详见 $log" }
}

if($Source -eq 'Cache' -and !$Cache){throw '需要 -Cache 指向独立获取并校验的 DAVID/STRING 快照，或明确选择 -Source Online。'}
New-Item -ItemType Directory -Path $target | Out-Null
if($Source -eq 'Cache'){
    Invoke-Stage3 $projectPython @((Join-Path $PSScriptRoot 'stage3_cache.py'),$Cache,$target) 'cache'
    Invoke-Stage3 $projectPython @((Join-Path $PSScriptRoot 'stage3_sources.py'),$Run) 'sources'
    Invoke-Stage3 $projectPython @((Join-Path $PSScriptRoot 'stage3_network.py'),$Run) 'network'
} else {
    Invoke-Stage3 $projectPython @((Join-Path $PSScriptRoot 'stage3_sources.py'),$Run,'--fetch') 'sources_online'
    Invoke-Stage3 $projectPython @((Join-Path $PSScriptRoot 'stage3_network.py'),$Run) 'network'
    Invoke-Stage3 $projectPython @((Join-Path $PSScriptRoot 'stage3_david.py'),$Run) 'DAVID_default'
    Invoke-Stage3 $projectPython @((Join-Path $PSScriptRoot 'stage3_david.py'),$Run,'--custom') 'DAVID_custom'
    Invoke-Stage3 $projectPython @((Join-Path $PSScriptRoot 'stage3_cache.py'),$target,$target,'--seal') 'cache_lock'
}
Invoke-Stage3 $projectPython @((Join-Path $PSScriptRoot 'stage3_enrich.py'), $Run) 'enrichment'
Invoke-Stage3 $projectR @('--vanilla', (Join-Path $PSScriptRoot 'stage3_roc.R'), $project, $Run) 'ROC'
Invoke-Stage3 $projectR @('--vanilla', (Join-Path $PSScriptRoot 'stage3_figures.R'), $project, $Run) 'figures'
Invoke-Stage3 $projectPython @((Join-Path $PSScriptRoot 'stage3_report.py'), $Run) 'report'
