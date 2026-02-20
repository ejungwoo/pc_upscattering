void draw_expected_crosssection()
{
    auto graph1 = new TGraph("data_references/dataset_beardmary_12Cpp12CHS_2ToHS.csv" ,"%lg, %lg");
    auto graph2 = new TGraph("data_references/dataset_beardmary_12Cpp12CHS_gsTo2.csv" ,"%lg, %lg");
    auto graph3 = new TGraph("data_references/dataset_beardmary_12Cpp12CHS_gsToHS.csv","%lg, %lg");
    auto graphDC = new TGraph("data_references/dataset_davidcary.csv","%lg, %lg");

    graph1 -> SetLineColor(kOrange);
    graph2 -> SetLineColor(kRed);
    graph3 -> SetLineColor(kBlue);
    graph1 -> SetLineWidth(2);
    graph2 -> SetLineWidth(2);
    graph3 -> SetLineWidth(2);

    graph1 -> SetLineStyle(9);
    graph2 -> SetLineStyle(9);

    graphDC -> SetMarkerStyle(20);
    graphDC -> SetMarkerSize(1.2);

    LKBinning bnnx(100,6.5,19);
    LKBinning bnny(100,5,400);
    auto hist = (bnnx*bnny).NewH2("frame",";E_{lab} (MeV);Cross section (mb)");
    hist -> SetStats(0);
    hist -> GetXaxis() -> SetLabelFont(132);
    hist -> GetYaxis() -> SetLabelFont(132);
    hist -> GetXaxis() -> SetTitleFont(132);
    hist -> GetYaxis() -> SetTitleFont(132);
    hist -> GetXaxis() -> SetLabelSize(0.045);
    hist -> GetYaxis() -> SetLabelSize(0.045);
    hist -> GetXaxis() -> SetTitleSize(0.055);
    hist -> GetYaxis() -> SetTitleSize(0.055);
    hist -> GetXaxis() -> SetTitleOffset(1.12);
    hist -> GetYaxis() -> SetTitleOffset(1.15);

    auto arrow = new TArrow(8,8,18,8);
    //arrow -> SetLineColor(kBlack);
    arrow -> SetLineColor(kCyan+2);
    arrow -> SetLineWidth(2);

    auto tt = new TLatex(13,10,"*Proposed energy range");
    tt -> SetTextFont(132);
    tt -> SetTextColor(kCyan+2);
    tt -> SetTextAlign(22);
    tt -> SetTextSize(0.05);

    auto ttDC = new TLatex(11.2,70,"Cary N. David (gs#rightarrowHS)");
    ttDC -> SetTextFont(132);
    //ttDC -> SetTextColor(kCyan+2);
    ttDC -> SetTextAlign(12);
    ttDC -> SetTextSize(0.05);

    auto tt3 = new TLatex(13.5,30,"Mary Beard (gs#rightarrowHS)");
    tt3 -> SetTextFont(132);
    tt3 -> SetTextColor(kBlue);
    tt3 -> SetTextAlign(12);
    tt3 -> SetTextSize(0.05);

    double ee = 0.1;
    auto graph_proposed = new TGraphAsymmErrors();
    graph_proposed -> SetFillColor(kCyan-10);
    graph_proposed -> SetFillStyle(3001);
    double ethick = 10;
    for (double x=8.7; x<=18; x+=0.1)
    {
        if (x>15.7&&x<16.3)
            continue;
        double y1 = graph3 -> Eval(x);
        double y2 = graphDC -> Eval(x);
        double y = 0.5*(y1 + y2);
        double yd = 0.5 * (abs(y2-y1));
        double yh = yd + y * (TMath::Power(10,ee) - 1);
        double yl = yd + y * (1 - TMath::Power(10,-ee));
        if (y1<y2) {
            yh = yd + y2 * (TMath::Power(10,ee) - 1);
            yl = yd + y1 * (1 - TMath::Power(10,-ee));
        }
        else {
            yh = yd + y1 * (TMath::Power(10,ee) - 1);
            yl = yd + y2 * (1 - TMath::Power(10,-ee));
        }
        if (x>10.8) {
            y = y1;
            yh = y * (TMath::Power(10,+ee) - 1);
            yl = y * (1 - TMath::Power(10,-ee));
        }
        graph_proposed -> SetPoint     (graph_proposed->GetN(), x, y);
        graph_proposed -> SetPointError(graph_proposed->GetN()-1, 0.5,0.5, yl, yh);
        if (x>17) graph_proposed -> SetPointError(graph_proposed->GetN()-1, 0.05, 0.05, yl, yh);
    }

    auto draw = new LKDrawing();
    draw -> Add(hist,"legendx");
    draw -> Add(graph_proposed,"3",".");
    draw -> Add(graph2,"l","Mary Beard (gs#rightarrow2^{+})");
    draw -> Add(graph1,"l","Mary Beard (2^{+}#rightarrowHS)");
    draw -> Add(graph3,"l",".");
    draw -> Add(graphDC,"pc",".");
    draw -> Add(arrow,"<>samel","Proposal range");
    draw -> Add(tt,"same",".");
    draw -> Add(ttDC,"",".");
    draw -> Add(tt3,"",".");
    draw -> SetOptStat(0);
    //draw -> SetCreateLegend(0,0.45,0.08);
    draw -> SetCreateLegend(0,0.35,0.08);
    draw -> SetLegendTransparent();
    draw -> SetLogy();
    //draw -> SetCanvasSize(900,800,false);
    draw -> SetCanvasSize(1100,800,false);
    //draw -> SetCanvasSize(1100,800,false);
    draw -> SetCanvasMargin(0.13,0.03,0.15,0.05);
    draw -> SetGrid();

    draw -> Draw();
    draw -> GetCanvas() -> SaveAs("figures/fig_expected_crosssection.png");
}
