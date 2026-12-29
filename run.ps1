param(
    [ValidateSet('Environment','Smoke','Real','History')][string]$Mode='Environment',
    [ValidateRange(1,6)][int]$Stage=1,
    [string]$Python=$env:CHEN_PYTHON,
    [string]$Rscript=$env:CHEN_RSCRIPT,
    [string]$JavaHome=$env:JAVA_HOME,
    [string]$RLibrary=$env:CHEN_R_LIB,
    [string]$Archive,
    [ValidateSet('Cache','Online')][string]$Source='Cache',
    [string]$Cache,
    [string]$RunName,
    [switch]$CheckOnly
)
$ErrorActionPreference='Stop'
function ToolPath([string]$Value,[string]$Default) {
    if(!$Value){$Value=$Default}
    (Get-Command $Value -CommandType Application -ErrorAction Stop).Source
}
function RunTool($Tool,[string[]]$ArgsList) {
    & $Tool @ArgsList
    if($LASTEXITCODE -ne 0){throw "命令失败（退出码 $LASTEXITCODE），请核对上方输入或运行环境提示。"}
}
Push-Location $PSScriptRoot
try {
    $env:CHEN_PYTHON=ToolPath $Python 'python'
    $env:PYTHONNOUSERSITE='1'
    $env:PYTHONDONTWRITEBYTECODE='1'
    if($JavaHome){$env:JAVA_HOME=(Resolve-Path -LiteralPath $JavaHome).Path}
    if(!$RLibrary -and (Test-Path -LiteralPath 'env/R-library' -PathType Container)){
        $RLibrary=Join-Path $PSScriptRoot 'env/R-library'
    }
    if($RLibrary){$env:CHEN_R_LIB=(Resolve-Path -LiteralPath $RLibrary).Path;$env:R_LIBS_USER=$env:CHEN_R_LIB}
    Remove-Item Env:LC_ALL,Env:LC_CTYPE,Env:LANG -ErrorAction SilentlyContinue
    RunTool $env:CHEN_PYTHON @('scripts/release_preflight.py','init')
    if($Mode -eq 'History'){RunTool $env:CHEN_PYTHON @('scripts/release_preflight.py','history','--archive',$Archive);return}
    if($Mode -eq 'Real'){
        RunTool $env:CHEN_PYTHON @('scripts/release_preflight.py','check','--stage',"$Stage")
        if($CheckOnly){return}
    }
    $env:CHEN_RSCRIPT=ToolPath $Rscript 'Rscript'
    if($Mode -eq 'Environment'){
        RunTool $env:CHEN_PYTHON @('--version')
        RunTool $env:CHEN_PYTHON @('-c','import importlib.metadata as m; print({p:m.version(p) for p in ("pyspark","pandas","numpy","pyarrow","networkx","pypdf")})')
        RunTool $env:CHEN_RSCRIPT @('--vanilla','-e','cat(R.version.string,"\n"); stopifnot(requireNamespace("jsonlite",quietly=TRUE))')
        $j='java';if($env:JAVA_HOME){$j=Join-Path $env:JAVA_HOME 'bin/java.exe'}
        RunTool $j @('-version')
        return
    }
    if($Mode -eq 'Smoke'){
        RunTool $env:CHEN_PYTHON @('scripts/release_smoke.py',$env:CHEN_RSCRIPT)
        return
    }
    if($Stage -eq 1){
        RunTool $env:CHEN_PYTHON @('scripts/download.py','geo')
        RunTool $env:CHEN_PYTHON @('scripts/download.py','gdc')
        RunTool $env:CHEN_PYTHON @('scripts/qc.py')
        return
    }
    if($Stage -eq 2){if(!$RunName){$RunName='stage2'};& scripts/run_stage2.ps1 -Run $RunName;return}
    if($Stage -eq 3){if(!$RunName){$RunName='stage3'};& scripts/run_stage3.ps1 -Run $RunName -Source $Source -Cache $Cache;return}
    $steps=@{4='run_stage4_revision.ps1';5='run_stage5.ps1';6='run_stage6.ps1'}
    & (Join-Path 'scripts' $steps[$Stage])
} finally {Pop-Location}
