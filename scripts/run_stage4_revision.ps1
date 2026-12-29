$ErrorActionPreference='Stop'
Push-Location (Join-Path $PSScriptRoot '..')
try {
    if(Test-Path -LiteralPath "results/replication/stage4_revision/model_lock_v2.json"){throw "已有第四阶段修正结果，请使用新的工作副本。"}

    Remove-Item Env:LC_ALL,Env:LC_CTYPE,Env:LANG -ErrorAction SilentlyContinue
    $python = $env:CHEN_PYTHON
    $r = $env:CHEN_RSCRIPT
    function Invoke-RevisionStep($exe,$argv,$stepName) {
        & $exe @argv 2>&1 | Tee-Object "logs/stage4_revision_$stepName.log"
        if($LASTEXITCODE -ne 0) { throw "步骤失败 $stepName" }
    }
    Invoke-RevisionStep $python @('scripts/stage4_prepare.py') 'clinical_input'
    Invoke-RevisionStep $python @('scripts/stage4_revision_prepare.py') 'prepare'
    Invoke-RevisionStep $r @('--vanilla',(Join-Path $PWD 'scripts/stage4_revision_cox.R'),$PWD.Path) 'cox'
    Invoke-RevisionStep $r @('--vanilla',(Join-Path $PWD 'scripts/stage4_revision_ipcw.R'),$PWD.Path) 'ipcw'
    Invoke-RevisionStep $python @('scripts/stage4_revision_spark.py') 'spark'
    Invoke-RevisionStep $r @('--vanilla',(Join-Path $PWD 'scripts/stage4_revision_figures.R'),$PWD.Path) 'figures'
    Invoke-RevisionStep $python @('scripts/stage4_revision_external.py') 'external'
    Invoke-RevisionStep $python @('scripts/stage4_revision_report.py') 'report'
} finally { Pop-Location }
