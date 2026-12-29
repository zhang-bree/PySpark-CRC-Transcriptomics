$ErrorActionPreference='Stop'
Push-Location (Join-Path $PSScriptRoot '..')
try {

    Remove-Item Env:LC_ALL,Env:LC_CTYPE,Env:LANG -ErrorAction SilentlyContinue
    $env:OPENBLAS_NUM_THREADS='1'
    $py = $env:CHEN_PYTHON
    $r = $env:CHEN_RSCRIPT
    function Step($exe,$argv,$tag) {
        & $exe @argv 2>&1 | Tee-Object "logs/stage6_$tag.log"
        if($LASTEXITCODE -ne 0){throw "步骤失败 $tag"}
    }
    function RS($n) { Step $r @('--vanilla',(Join-Path $PWD "scripts/stage6_$n.R"),$PWD.Path) $n }
    if(Test-Path -LiteralPath 'results/extension/stage6/external_model_lock.json'){throw '已有阶段六结果，请使用新的工作副本。'}
    RS 'models'
    Step $py @('scripts/stage6_tuning_verify.py') 'tuning_verify'
    Step $py @('scripts/stage6_batch.py') 'batch'
    RS 'batch_clinical'
    Step $py @('scripts/stage6_technical_verify.py') 'technical_verify'
    Copy-Item -LiteralPath 'scripts/stage6_external_OS_evidence.json' -Destination 'results/extension/stage6/external_OS_evidence.json'
    Step $py @('scripts/stage6_gate.py') 'external_gate'
    RS 'external'
    Step $py @('scripts/stage6_report.py') 'report'
    RS 'figures'

} finally { Pop-Location }

