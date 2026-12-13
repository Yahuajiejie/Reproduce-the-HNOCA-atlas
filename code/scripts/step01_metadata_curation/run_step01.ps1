<#
.SYNOPSIS
    Step 1 Windows PowerShell 封装脚本：HNOCA 元数据整理、数据下载与流式核验
.DESCRIPTION
    对应 He et al. (Nature, 2024) Methods 第一小节：
    Metadata curation and harmonization of human neural organoid scRNA-seq datasets
.EXAMPLE
    .\code\scripts\step01_metadata_curation\run_step01.ps1 -Mode self_test
    .\code\scripts\step01_metadata_curation\run_step01.ps1 -Mode list_zenodo
    .\code\scripts\step01_metadata_curation\run_step01.ps1 -Mode download
    .\code\scripts\step01_metadata_curation\run_step01.ps1 -Mode audit_h5ad
#>

param(
    [ValidateSet("list_zenodo", "download", "audit_h5ad", "harmonize_raw", "self_test", "all")]
    [string]$Mode = "audit_h5ad",

    [string]$CondaEnv = "hnoca",

    [string]$Config = "code\config\step01_curation.yaml",

    [string[]]$ZenodoFiles = @(),

    [string]$H5adPath = "",

    [string]$RawManifest = "",

    [string]$MatrixKey = "",

    [int]$ChunkSize = 0,

    [switch]$SkipEnsembl,

    [switch]$SkipMatrixScan,

    [switch]$ForceRebuildEnsembl
)

$ErrorActionPreference = "Stop"

# 强制 PowerShell 与 Python 统一使用 UTF-8 编码，防止中文日志乱码
[Console]::OutputEncoding = [System.Text.Encoding]::UTF8
$OutputEncoding = [System.Text.Encoding]::UTF8
$env:PYTHONUTF8 = "1"

# 自动定位项目根目录 (GenomeAnalysis\)
$ScriptDir = Split-Path -Parent $MyInvocation.MyCommand.Path
$ProjectRoot = Split-Path -Parent (Split-Path -Parent (Split-Path -Parent $ScriptDir))

Push-Location $ProjectRoot
try {
    $PyScript = "code\scripts\step01_metadata_curation\run_step01.py"
    $PyArgs = @($PyScript, "--config", $Config, "--mode", $Mode)

    if ($ZenodoFiles.Count -gt 0) {
        $PyArgs += "--zenodo-files"
        $PyArgs += $ZenodoFiles
    }
    if ($H5adPath -ne "") {
        $PyArgs += @("--h5ad-path", $H5adPath)
    }
    if ($RawManifest -ne "") {
        $PyArgs += @("--raw-manifest", $RawManifest)
    }
    if ($MatrixKey -ne "") {
        $PyArgs += @("--matrix-key", $MatrixKey)
    }
    if ($ChunkSize -gt 0) {
        $PyArgs += @("--chunk-size", "$ChunkSize")
    }
    if ($SkipEnsembl) {
        $PyArgs += "--skip-ensembl"
    }
    if ($SkipMatrixScan) {
        $PyArgs += "--skip-matrix-scan"
    }
    if ($ForceRebuildEnsembl) {
        $PyArgs += "--force-rebuild-ensembl"
    }

    Write-Host "============================================================" -ForegroundColor Cyan
    Write-Host " HNOCA Step 1: Metadata Curation & Feature Harmonization" -ForegroundColor Cyan
    Write-Host " Project Root : $ProjectRoot" -ForegroundColor Gray
    Write-Host " Mode         : $Mode" -ForegroundColor Gray
    Write-Host " Conda Env    : $CondaEnv" -ForegroundColor Gray
    Write-Host "============================================================" -ForegroundColor Cyan

    $CondaCmd = Get-Command conda -ErrorAction SilentlyContinue
    if ($CondaEnv -ne "" -and $env:CONDA_DEFAULT_ENV -ne $CondaEnv -and $null -ne $CondaCmd) {
        Write-Host "[Info] 使用 conda run -n $CondaEnv 启动 Python..." -ForegroundColor Yellow
        & conda run --no-capture-output -n $CondaEnv python @PyArgs
    }
    else {
        Write-Host "[Info] 使用当前环境 Python 执行..." -ForegroundColor Yellow
        & python @PyArgs
    }

    if ($LASTEXITCODE -ne 0) {
        throw "Step 1 执行失败，Python 退出码: $LASTEXITCODE"
    }

    Write-Host ""
    Write-Host "[Done] Step 1 运行成功！" -ForegroundColor Green
    if ($Mode -eq "audit_h5ad" -or $Mode -eq "all") {
        Write-Host "  - 审计报告: $ProjectRoot\results\step01_curation\step01_audit_report.md"
        Write-Host "  - Fig 1b 图: $ProjectRoot\results\step01_curation\figures\fig1b_metadata_overview.png"
        Write-Host "  - 诊断图表 : $ProjectRoot\results\step01_curation\figures\step01_curation_diagnostics.png"
    }
    elseif ($Mode -eq "list_zenodo" -or $Mode -eq "download") {
        Write-Host "  - Zenodo 清单: $ProjectRoot\data\raw\zenodo_11203684_manifest.json"
    }
}
finally {
    Pop-Location
}
