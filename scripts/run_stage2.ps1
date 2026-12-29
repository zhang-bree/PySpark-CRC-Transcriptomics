param([ValidatePattern('^[A-Za-z0-9_-]+$')][string] $Run = 'stage2')
$ErrorActionPreference = 'Stop'
$project = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '..')).Path
$projectPython = $env:CHEN_PYTHON
$projectR = $env:CHEN_RSCRIPT

# 使用已配置的 Windows 运行时，在本次 PowerShell 进程内清除继承的区域设置。
Remove-Item Env:LC_ALL,Env:LC_CTYPE,Env:LANG,Env:CHEN_STAGE2_PRIMARY_ONLY -ErrorAction SilentlyContinue
$env:PYTHONIOENCODING = 'utf-8'

function Invoke-StageStep {
    param([string] $Executable, [string[]] $Arguments, [string] $LogTag)
    $log = Join-Path $project "logs/${Run}_$LogTag.log"
    & $Executable @Arguments 2>&1 | Tee-Object -FilePath $log
    if ($LASTEXITCODE -ne 0) { throw "运行 $LogTag 失败。日志位于 $log" }
}

if(Test-Path -LiteralPath (Join-Path $project "results/replication/$Run/intersection_R/common_all.tsv")){throw "已有该运行的阶段二结果，请更换运行名。"}
# 每步通过检查后才运行下一步。原始数据和第一阶段报告保持原位。
Invoke-StageStep $projectPython @((Join-Path $PSScriptRoot 'stage2_prepare.py'), $Run) 'prepare'
Invoke-StageStep $projectR @('--vanilla', (Join-Path $PSScriptRoot 'stage2_de.R'), $project, $Run) 'R_de'
Invoke-StageStep $projectR @('--vanilla', (Join-Path $PSScriptRoot 'stage2_intersection.R'), $project, $Run) 'R_intersection'
Invoke-StageStep $projectPython @((Join-Path $PSScriptRoot 'stage2_spark.py'), $Run) 'spark'
Invoke-StageStep $projectPython @((Join-Path $PSScriptRoot 'stage2_report.py'), $Run) 'report'
