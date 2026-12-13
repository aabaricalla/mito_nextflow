# export_poster_pdf.ps1
# Exporta automáticamente los archivos PPTX del póster a formato PDF usando PowerPoint COM
$ErrorActionPreference = "Stop"

$scriptDir = Split-Path -Parent $MyInvocation.MyCommand.Path
$projectDir = Split-Path -Parent $scriptDir

$files = @(
    @{
        Pptx = Join-Path $projectDir "poster_mito_nextflow_es.pptx"
        Pdf  = Join-Path $projectDir "poster_mito_nextflow_es.pdf"
    },
    @{
        Pptx = Join-Path $projectDir "poster_mito_nextflow_en.pptx"
        Pdf  = Join-Path $projectDir "poster_mito_nextflow_en.pdf"
    }
)

Write-Host "Iniciando PowerPoint COM Automation..."
$ppt = New-Object -ComObject PowerPoint.Application

try {
    foreach ($item in $files) {
        $pptxPath = $item.Pptx
        $pdfPath  = $item.Pdf

        if (-not (Test-Path $pptxPath)) {
            Write-Warning "Archivo no encontrado: $pptxPath"
            continue
        }

        Write-Host "Abriendo: $pptxPath"
        # Open(Path, ReadOnly, Untitled, WithWindow)
        $presentation = $ppt.Presentations.Open($pptxPath, [Microsoft.Office.Core.MsoTriState]::msoTrue, [Microsoft.Office.Core.MsoTriState]::msoFalse, [Microsoft.Office.Core.MsoTriState]::msoFalse)
        
        Write-Host "Guardando como PDF: $pdfPath"
        # 32 = ppSaveAsPDF
        $presentation.SaveAs($pdfPath, 32)

        # Exportar imagen de previsualización PNG en alta resolución
        $pngPath = [System.IO.Path]::ChangeExtension($pdfPath, ".png")
        Write-Host "Exportando previsualización PNG: $pngPath"
        $presentation.Slides.Item(1).Export($pngPath, "PNG", 1920, 2560)

        $presentation.Close()

        $fileInfo = Get-Item $pdfPath
        $sizeMB = [math]::Round($fileInfo.Length / 1MB, 2)
        Write-Host "[OK] PDF generado con éxito: $pdfPath ($sizeMB MB)" -ForegroundColor Green
        if ($fileInfo.Length -le 8MB) {
            Write-Host "  -> Cumple con el requisito de Genome Informatics (<= 8 MB)" -ForegroundColor Green
        } else {
            Write-Warning "  -> ADVERTENCIA: El archivo supera los 8 MB"
        }
    }
}
finally {
    $ppt.Quit()
    [System.Runtime.Interopservices.Marshal]::ReleaseComObject($ppt) | Out-Null
    [System.GC]::Collect()
    [System.GC]::WaitForPendingFinalizers()
    Write-Host "PowerPoint finalizado correctamente."
}
