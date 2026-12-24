include("../PlotResults/PlotResults.jl")
include("TISolver.jl")

function PlotPGBErrors(SC::Int; SaveFig::Bool=false, w::Float64=7.50, h::Float64=5.50, 
    PlotLegend::Bool=false)

    FileName    = "$(ResUbi)LIRKHyp_SC$(SC).jld2"
    fnorms      = load(FileName, "fnorms")
    gnorms      = load(FileName, "gnorms")
    pnorms      = load(FileName, "pnorms")
    errs        = load(FileName, "errs")
    
    colorv      = PyPlotColors("jet2", 5)
    
    PyPlotFigure(w=w, h=h, bottom=1.0, left=1.0, right=0.2, top=0.0)
    viter       = Vector(0:length(gnorms)-1)
    semilogy(viter, fnorms, color=colorv[5], 
        label=latexstring("\\left\\lVert\\mathbf{f}^k\\right\\rVert_X"), 
        linewidth=0.8)
    semilogy(viter, gnorms, color=colorv[4], 
        label=latexstring("\\left\\lVert\\widehat{\\mathbf{f}}^k\\right\\rVert_X"), 
        linewidth=0.8)
    semilogy(viter, pnorms, color=colorv[2], 
        label=latexstring("\\left\\lVert\\mathbf{x}^{k+1}-\\mathbf{x}^{k}\\right\\rVert_X"), 
        linewidth=0.8)
    semilogy(viter, errs, color=colorv[1], 
        label=latexstring("\\left\\lVert\\mathbf{x}^k-\\mathbf{x}^{\\mathrm{ex}}\\right\\rVert_X"), 
        linewidth=0.8)
    
    if PlotLegend
        legend(loc="best", fontsize=6.5, labelspacing=0.5)
    end
    xlabel(latexstring("k"), fontsize=7.5)
    tick_params(axis="both", which="both", labelsize=6.5)
    grid("on")
    
    if SaveFig
        savefig("$(FigUbi)SC$(SC)_errors.png", dpi=800, pad_inches=0)
    end
    
end

function PlotPGBConvergence(SC::Int; SaveFig::Bool=false, w::Float64=7.50, h::Float64=5.50, 
    PlotLegend::Bool=false)

    FileName    = "$(ResUbi)LIRKHyp_SC$(SC).jld2"
    fnorms      = load(FileName, "fnorms")
    gnorms      = load(FileName, "gnorms")
    pnorms      = load(FileName, "pnorms")
    errs        = load(FileName, "errs")
    N           = length(gnorms)
    viter       = Vector(0:N-1)
    colorv      = PyPlotColors("jet2", 5)
    
    #Plot alpha's:
    dlog_gnorms     = vcat(NaN, diff(log.(gnorms)))
    dlog_pnorms     = vcat(NaN, diff(log.(pnorms)))
    dlog_errs       = vcat(NaN, diff(log.(errs)))
    alpha_gnorms    = vcat(NaN, NaN, dlog_gnorms[3:N]./dlog_gnorms[2:N-1])
    alpha_pnorms    = vcat(NaN, NaN, dlog_pnorms[3:N]./dlog_pnorms[2:N-1])
    alpha_errs      = vcat(NaN, NaN, dlog_errs[3:N]./dlog_errs[2:N-1])
    #
    PyPlotFigure(w=w, h=h, bottom=1.0, left=1.0, right=0.2, top=0.0)
    semilogy(viter, alpha_gnorms, color=colorv[4], 
        label=latexstring("\\left\\lVert\\mathbf{f}^k\\right\\rVert_X"), 
        linewidth=0.8)
    semilogy(viter, alpha_pnorms, color=colorv[2], 
        label=latexstring("\\left\\lVert\\mathbf{x}^{k+1}-\\mathbf{x}^{k}\\right\\rVert_X"), 
        linewidth=0.8)
    semilogy(viter, alpha_errs, color=colorv[1], 
        label=latexstring("\\left\\lVert\\mathbf{x}^k-\\mathbf{x}^{\\mathrm{ex}}\\right\\rVert_X"), 
        linewidth=0.8)
    if PlotLegend
        legend(loc="best", fontsize=6.5, labelspacing=0.5)
    end
    xlabel(latexstring("k"), fontsize=7.5)
    tick_params(axis="both", which="both", labelsize=6.5)
    grid("on")
    if SaveFig
        savefig("$(FigUbi)SC$(SC)_convergence.png", dpi=800, pad_inches=0)
    end
    
    #Plot C's:
    C_gnorms        = vcat(NaN, gnorms[2:N]./gnorms[1:N-1].^alpha_gnorms[2:N])
    C_errs          = vcat(NaN, errs[2:N]./errs[1:N-1].^alpha_errs[2:N])
    C_pnorms        = vcat(NaN, pnorms[2:N]./pnorms[1:N-1].^alpha_pnorms[2:N])
    #
    PyPlotFigure(w=w, h=h, bottom=1.0, left=1.0, right=0.2, top=0.0)
    semilogy(viter, C_gnorms, color=colorv[4], 
        label=latexstring("\\left\\lVert\\mathbf{f}^k\\right\\rVert_X"), 
        linewidth=0.8)
    semilogy(viter, C_pnorms, color=colorv[2], 
        label=latexstring("\\left\\lVert\\mathbf{x}^{k+1}-\\mathbf{x}^{k}\\right\\rVert_X"), 
        linewidth=0.8)
    semilogy(viter, C_errs, color=colorv[1], 
        label=latexstring("\\left\\lVert\\mathbf{x}^k-\\mathbf{x}^{\\mathrm{ex}}\\right\\rVert_X"), 
        linewidth=0.8)
    if PlotLegend
        legend(loc="best", fontsize=6.5, labelspacing=0.5)
    end
    xlabel(latexstring("k"), fontsize=7.5)
    tick_params(axis="both", which="both", labelsize=6.5)
    grid("on")
    if SaveFig
        savefig("$(FigUbi)SC$(SC)_convergence.png", dpi=800, pad_inches=0)
    end
    
end

function PlotPGBIndices(SC::Int; SaveFig::Bool=false, w::Float64=7.50, h::Float64=6.50, 
    PlotLegend::Bool=false)

    FileName    = "$(ResUbi)LIRKHyp_SC$(SC).jld2"
    fnorms      = load(FileName, "fnorms")
    gnorms      = load(FileName, "gnorms")
    pnorms      = load(FileName, "pnorms")
    errs        = load(FileName, "errs")
    
    colorv      = PyPlotColors("jet2", 5)
    
    PyPlotFigure(w=w, h=h, bottom=1.0, left=1.0, right=0.2, top=0.0)
    viter       = Vector(0:length(gnorms)-1)
    semilogy(viter, 0.0*viter .+ 1.0, color="g", linestyle="dashed",
        label="ratio=1", linewidth=1.0)
    semilogy(viter, fnorms./errs, color=colorv[5], 
        label=latexstring("\\left\\lVert\\mathbf{f}^k\\right\\rVert_X / \\mathcal{E}_A^k"), 
        linewidth=0.8)
    semilogy(viter, gnorms./errs, color=colorv[4], 
        label=latexstring("\\left\\lVert\\widehat{\\mathbf{f}}^k\\right\\rVert_X / \\mathcal{E}_A^k"), 
        linewidth=0.8)
    semilogy(viter, pnorms./errs, color=colorv[2], 
        label=latexstring("\\left\\lVert\\mathbf{x}^{k+1}-\\mathbf{x}^{k}\\right\\rVert_X / \\mathcal{E}_A^k"), 
        linewidth=0.8)
    if PlotLegend
        legend(loc="best", fontsize=6.5, labelspacing=0.5)
    end
    xlabel(latexstring("k"), fontsize=7.5)
    tick_params(axis="both", which="both", labelsize=6.5)
    grid("on")
    
    if SaveFig
        savefig("$(FigUbi)SC$(SC)_indicators.png", dpi=800, pad_inches=0)
    end
    
end

function CompareErrors(StudyCase::String; SaveFig::Bool=false, w::Float64=4.5, h::Float64=5.50)

    SCvv1       = NaN
    m           = NaN
    flims       = NaN
    errlims     = NaN
    klims       = NaN
    if StudyCase == "Burgers1_m20" #epsilon=1e-4, m=20
        SCvv1   =   [[6201,6204,6207,6210]]
        m       =   20
        flims   =   [ 9e-13, 2e-2 ]
        errlims =   [ 9e-10, 2e0 ]
        klims   =   [ -2, 102 ]
    elseif false && StudyCase == "Burgers1_m100" #epsilon=1e-4, m=100
        SCvv1   =   [[6202,6205,6208,6211]]
        m       =   100
    elseif StudyCase == "Burgers1_m400" #epsilon=1e-4, m=400
        SCvv1   =   [[6203,6206,6209,6212]]
        m       =   Inf
        flims   =   [ 9e-13, 2e-2 ]
        errlims =   [ 9e-10, 2e0 ]
        klims   =   [ -2, 102 ]
    elseif StudyCase == "Burgers2_m20" #epsilon=1e+2, m=20
        SCvv1   =   [[6301,6304,6307,6310]]
        m       =   20
        flims   =   [ 9e-10, 2e10 ]
        errlims =   [ 9e-12, 2e6 ]
        klims   =   [ -10, 410 ]
    elseif StudyCase == "Burgers2_m100" #epsilon=1e+2, m=100
        SCvv1   =   [[6302,6305,6308,6311]]
        m       =   100
        flims   =   [ 9e-10, 2e10 ]
        errlims =   [ 9e-12, 2e6 ]
        klims   =   [ -10, 410 ]
    elseif StudyCase == "Burgers2_m400" #epsilon=1e+2, m=400
        SCvv1   =   [[6303,6306,6309,6312]]
        m       =   Inf
        flims   =   [ 9e-10, 2e10 ]
        errlims =   [ 9e-12, 2e6 ]
        klims   =   [ -10, 410 ]
    elseif StudyCase == "cylinder1_m20" #u0=0.3, m=20
        SCvv1   =   [[7101,7104,7107,7110]]
        m       =   20
        flims   =   [ 9e-13, 2e-3 ]
        errlims =   [ 9e-10, 2e0 ]
        klims   =   [ -20, 520 ]
    elseif StudyCase == "cylinder1_m100" #u0=0.3, m=100
        SCvv1   =   [[7102,7105,7108,7111]]
        m       =   100
        flims   =   [ 9e-13, 2e-3 ]
        errlims =   [ 9e-10, 2e0 ]
        klims   =   [ -20, 520 ]
    elseif StudyCase == "cylinder1_m600" #u0=0.3, m=600
        SCvv1   =   [[7103,7106,7109,7112]]
        m       =   Inf
        flims   =   [ 9e-13, 2e-3 ]
        errlims =   [ 9e-10, 2e0 ]
        klims   =   [ -20, 520 ]
    elseif StudyCase == "cylinder2_m20" #u0=0.75, m=20
        SCvv1   =   [[7201,7204,7207,7210]]
        m       =   20
        flims   =   [ 9e-13, 2e4 ]
        errlims =   [ 9e-11, 2e2 ]
        klims   =   [ -20, 520 ]
    elseif StudyCase == "cylinder2_m100" #u0=0.75, m=100
        SCvv1   =   [[7202,7205,7208,7211]]
        m       =   100
        flims   =   [ 9e-13, 2e4 ]
        errlims =   [ 9e-11, 2e2 ]
        klims   =   [ -20, 520 ]
    elseif StudyCase == "cylinder2_m600" #u0=0.75, m=600
        SCvv1   =   [[7203,7206,7209,7212]]
        m       =   Inf
        flims   =   [ 9e-13, 2e4 ]
        errlims =   [ 9e-11, 2e2 ]
        klims   =   [ -20, 520 ]
    else
        println("The case ", StudyCase, " does not exist.")
        return
    end
    
    #Loop cases:
    SCv         = SCvv1[1]
    iMethod     = [3,4,1,2]
    colorv      = PyPlotColors("jet2", 5)
    iColor      = [5,4,2,1]
    labelv      = ["I-L", "I-R", "II-L", "II-R"]
    w_extra     = 0.0
    if m==20
        w_extra = 1.4
    end
    fig1        = PyPlotFigure(w=w+w_extra, h=h, bottom=0.1, left=0.1+w_extra, right=0.1, top=0.6)
    fig2        = PyPlotFigure(w=w+w_extra, h=h+0.4, bottom=1.0, left=0.1+w_extra, right=0.1, top=0.1)
    for ii=1:4
        
        FileName    = "$(ResUbi)LIRKHyp_SC$(SCv[iMethod[ii]]).jld2"
        fnorms      = load(FileName, "fnorms")
        gnorms      = load(FileName, "gnorms")
        pnorms      = load(FileName, "pnorms")
        errs        = load(FileName, "errs")
        viter       = Vector(0:length(gnorms)-1)
        
        figure(fig1)
        semilogy(viter, fnorms, color=colorv[iColor[ii]], 
            label=labelv[ii], 
            linewidth=0.8)
        figure(fig2)
        semilogy(viter, errs, color=colorv[iColor[ii]], 
            label=labelv[ii], 
            linewidth=0.8)

    end
    
    figure(fig1)
    xlim(klims)
    ylim(flims)
    if m==20
        ylabel(latexstring("\\left\\lVert\\mathbf{f}^k\\right\\rVert_X"), 
            fontsize=7.5, rotation=90, labelpad=0.5)
    end
    tick_params(axis="both", which="both", labelsize=6.5)
    if m==20
        legend(loc="best", fontsize=6.5, labelspacing=0.5)
    end
    if isfinite(m)
        title(latexstring("m=", m), fontsize=7.5)
    else
        title(latexstring("m=\\infty"), fontsize=7.5)
    end
    grid("on")
    
    figure(fig2)
    xlim(klims)
    ylim(errlims)
    xlabel(latexstring("k"), fontsize=7.5)
    if m==20
        ylabel(latexstring("\\mathcal{E}_A^k"), fontsize=7.5, rotation=90)
    end
    tick_params(axis="both", which="both", labelsize=6.5)
    grid("on")
    if SaveFig
        figure(fig1)
        savefig("$(FigUbi)$(StudyCase)_f.png", dpi=800, pad_inches=0)
        figure(fig2)
        savefig("$(FigUbi)$(StudyCase)_EcalA.png", dpi=800, pad_inches=0)
    end
    
end

function CompareErrorsZoom(StudyCase::String; SaveFig::Bool=false, w::Float64=4.5, h::Float64=5.50)

    SCvv1       = NaN
    m           = NaN
    flims       = NaN
    errlims     = NaN
    klims       = NaN
    if StudyCase == "Burgers2_m20" #epsilon=1e+2, m=20
        SCvv1   =   [[6301,6304,6307,6310]]
        m       =   20
        flims   =   [ 9e-1, 2e8 ]
        errlims =   [ 9e-2, 2e2 ]
        klims   =   [ 0, 6 ]
    elseif StudyCase == "cylinder2_m20" #u0=0.75, m=20
        SCvv1   =   [[7201,7204,7207,7210]]
        m       =   20
        flims   =   [ 9e-5, 2e4 ]
        errlims =   [ 9e-2, 2e2 ]
        klims   =   [ 0, 10 ]
    else
        println("The case ", StudyCase, " does not exist.")
        return
    end
    
    #Loop cases:
    SCv         = SCvv1[1]
    iMethod     = [3,4,1,2]
    colorv      = PyPlotColors("jet2", 5)
    iColor      = [5,4,2,1]
    labelv      = ["I-L", "I-R", "II-L", "II-R"]
    w_extra     = 1.4
    fig1        = PyPlotFigure(w=w+w_extra+0.3, h=h, bottom=1.0, left=0.1+w_extra, right=0.5, top=0.1)
    fig2        = PyPlotFigure(w=w+w_extra, h=h, bottom=1.0, left=0.1+w_extra, right=0.2, top=0.1)
    for ii=1:4
        
        FileName    = "$(ResUbi)LIRKHyp_SC$(SCv[iMethod[ii]]).jld2"
        fnorms      = load(FileName, "fnorms")
        gnorms      = load(FileName, "gnorms")
        pnorms      = load(FileName, "pnorms")
        errs        = load(FileName, "errs")
        viter       = Vector(0:length(gnorms)-1)
        
        figure(fig1)
        semilogy(viter, fnorms, color=colorv[iColor[ii]], 
            label=labelv[ii], 
            linewidth=0.8)
        figure(fig2)
        semilogy(viter, errs, color=colorv[iColor[ii]], 
            label=labelv[ii], 
            linewidth=0.8)

    end
    
    figure(fig1)
    xlim(klims)
    ylim(flims)
    xlabel(latexstring("k"), fontsize=7.5)
    ylabel(latexstring("\\left\\lVert\\mathbf{f}^k\\right\\rVert_X"), 
        fontsize=7.5, rotation=90, labelpad=6.0)
    tick_params(axis="both", which="both", labelsize=6.5)
    legend(loc="best", fontsize=6.5, labelspacing=0.5)
    grid("on")
    
    figure(fig2)
    xlim(klims)
    ylim(errlims)
    xlabel(latexstring("k"), fontsize=7.5)
    ylabel(latexstring("\\mathcal{E}_A^k"), fontsize=7.5, rotation=90, labelpad=6.0)
    tick_params(axis="both", which="both", labelsize=6.5)
    grid("on")
    if SaveFig
        figure(fig1)
        savefig("$(FigUbi)$(StudyCase)_Zoom_f.png", dpi=800, pad_inches=0)
        figure(fig2)
        savefig("$(FigUbi)$(StudyCase)_Zoom_EcalA.png", dpi=800, pad_inches=0)
    end
    
end
