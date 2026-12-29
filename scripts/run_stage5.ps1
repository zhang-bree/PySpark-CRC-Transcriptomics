$ErrorActionPreference='Stop'
Push-Location (Join-Path $PSScriptRoot '..')
try {
    if(Test-Path -LiteralPath 'results/extension/stage5/cluster_lock.json') { throw '请在保留前四阶段、尚无第五阶段结果的项目副本中重跑。' }
    Remove-Item Env:LC_ALL,Env:LC_CTYPE,Env:LANG -ErrorAction SilentlyContinue
    $env:OPENBLAS_NUM_THREADS='1'
    $env:OMP_NUM_THREADS='1'
    $py = $env:CHEN_PYTHON
    $r = $env:CHEN_RSCRIPT
    function Step($exe,$argv,$tag) {
        & $exe @argv 2>&1 | Tee-Object "logs/stage5_$tag.log"
        if($LASTEXITCODE -ne 0){throw "步骤失败 $tag"}
    }
    function RS($name) { Step $r @('--vanilla',(Join-Path $PWD "scripts/stage5_$name.R"),$PWD.Path) $name }
    Step $py @('scripts/stage5_common.py') 'input'
    Step $py @('scripts/stage5_external_expression.py') 'external_expression'
    Step $py @('scripts/stage5_duplicate_audit.py') 'duplicate_audit'
    RS 'transfer_train'
    Copy-Item -LiteralPath 'scripts/stage5_GSE39582_endpoint_evidence.json' -Destination 'results/extension/stage5/GSE39582_endpoint_evidence.json'
    Step $py @('scripts/stage5_clinical.py') 'clinical'
    RS 'external_evaluate'
    Step $py @('scripts/stage5_cluster.py') 'spark'
    Step $py @('scripts/stage5_verify.py') 'verify'
    Step $py @('scripts/stage5_cluster_transfer.py') 'cluster_transfer'
    RS 'cluster_clinical'
    RS 'figures'
    Step $py @('scripts/stage5_report.py') 'report'
} finally { Pop-Location }
