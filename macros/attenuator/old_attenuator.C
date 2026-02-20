double CircleIntersectionArea(double x1, double y1, double r1, double x2, double y2, double r2);

void attenuator()
{
    double wFull = 40; // width of active tantalium aread
    double xMid = 0.5*wFull;
    int ndivx = 500;
    int ndivy = 500;

    auto top = new LKDrawingGroup("attenuator_simulation");

    for (auto attn_idx : {3})
    {
        double wActive = 36; // width of active tantalium aread
        double hActive = 36; // height of active tantalium aread
        double rActive = 0.5*36; // height of active tantalium aread
        int rmdr = 1;

        vector<double> hole_diameter_array = {0.14,0.16,0.18,0.2,0.22,0.24};
        //vector<double> hole_diameter_array = {0.14,0.16};
        double attn_factor = 0;
        if (attn_idx==1) { attn_factor = 1.E-1; }
        if (attn_idx==2) { attn_factor = 1.E-2; }
        if (attn_idx==3) { attn_factor = 1.E-3; }
        if (attn_idx==4) { attn_factor = 1.E-4; hActive = 48; rmdr = 0; }

        auto nTestHoles = hole_diameter_array.size();
        auto group = top -> CreateGroup(Form("a%d",attn_idx));
        group -> SetPadVerticalNumbering();
        group -> SetCanvasDivision(nTestHoles,3);
        double dxCanvas = 500;
        group -> SetCanvasSize(dxCanvas*nTestHoles,3*dxCanvas);

        for (auto iHole=0; iHole<nTestHoles; ++iHole)
        {
            auto draw1 = group -> CreateDrawing(Form("a%d_%d_0",attn_idx,iHole));
            auto draw2 = group -> CreateDrawing(Form("a%d_%d_1",attn_idx,iHole));
            auto draw3 = group -> CreateDrawing(Form("a%d_%d_2",attn_idx,iHole));

            double hole_diameter = hole_diameter_array[iHole];
            //double hole_diameter = 0.14; // diameter of the hole
            double hole_radius = 0.5*hole_diameter; // radius of the hole

            double x0 = 0.5*(wFull - wActive);
            double y0 = 0.5*(wFull - hActive);
            double hole_size = hole_radius*hole_radius*TMath::Pi();
            double attn_size = wActive*hActive;
            int hole_number = int(100*hole_diameter);

            double number_of_holes = (attn_size*attn_factor)/hole_size;
            double x_dist = sqrt(2*hole_size/sqrt(3)/attn_factor);
            double y_dist = sqrt(3)*x_dist/2;

            auto ny = int(hActive/y_dist)+1;
            auto nx1 = int(wActive/x_dist)+1;
            auto nx = nx1;

            auto hist = new TH2D(Form("hist_10M%d_%d",attn_idx,hole_number),";x (mm);y (mm)",100,0,wFull,100,0,wFull);
            hist -> SetStats(0);
            TString cname2 = Form("cvs_%d_%d",attn_idx,hole_number);
            draw1 -> Add(hist);

            auto graphHoles = new TGraph();
            graphHoles -> SetMarkerStyle(24);
            graphHoles -> SetMarkerSize(0.8);

            auto graphActive = new TGraph();
            for (auto i=0; i<=100; ++i)
                graphActive -> SetPoint(graphActive->GetN(), rActive*cos(i*TMath::Pi()/50)+xMid, rActive*sin(i*TMath::Pi()/50)+xMid);
            graphActive -> SetLineStyle(2);
            draw1 -> Add(graphActive,"samel");

            for (auto yy : {y0,xMid,wFull-y0}) {
                auto line = new TLine(0,yy,wFull,yy);
                line -> SetLineStyle(2);
                draw1 -> Add(line,"samel");
            }
            for (auto xx : {x0,xMid,wFull-x0}) {
                auto line = new TLine(xx,0,xx,wFull);
                line -> SetLineStyle(2);
                draw1 -> Add(line,"samel");
            }

            double xLow  = x0;
            double xHigh = x0 + (nx-1)*x_dist;
            double yLow  = y0;
            double yHigh = y0 + (ny-1)*y_dist;
            double dxi = (xMid-0.5*(xLow+xHigh));
            double dyi = (xMid-0.5*(yLow+yHigh));
            double xi = x0+dxi;
            double yi = y0+dyi;
            vector<TVector3> points;
            for (auto iy=0; iy<ny; ++iy)
            {
                nx = nx1;
                //if (iy%2==1) nx = nx2;
                double yh = yi + iy*y_dist;
                for (auto ix=0; ix<nx; ++ix)
                {
                    double xh = xi + ix*x_dist;
                    if (iy%2==rmdr) xh = xh + 0.5*x_dist;
                    if (xh>x0+wActive) continue;
                    if ((xMid-xh)*(xMid-xh)+(xMid-yh)*(xMid-yh)>rActive*rActive) continue;
                    graphHoles -> SetPoint(graphHoles->GetN(), xh, yh);
                    points.push_back(TVector3(xh,yh,0));
                }
            }
            draw1 -> Add(graphHoles,"samep");

            TString title = Form("10^{-%d}, #phi=%.2f, n_{hole}=%d, dist_{hole}=%.2f",attn_idx,hole_diameter,int(points.size()),x_dist);
            hist -> SetTitle(title);

            if (1)
            {
                auto graphCircle0 = new TGraph();
                auto graphCircle1 = new TGraph();
                auto graphSimCenter = new TGraph();
                auto graphSimCenterRange = new TGraph();
                double xs1 = xMid - 0.5*x_dist;
                double xs2 = xMid + 0.5*x_dist;
                double ys1 = xMid - 0.5*y_dist;
                double ys2 = xMid + 0.5*y_dist;
                graphSimCenterRange -> SetPoint(0,xs1,ys1);
                graphSimCenterRange -> SetPoint(1,xs1,ys2);
                graphSimCenterRange -> SetPoint(2,xs2,ys2);
                graphSimCenterRange -> SetPoint(3,xs2,ys1);
                graphSimCenterRange -> SetPoint(4,xs1,ys1);
                double sample_radius = 15;
                int count = 0;
                auto histSampleCount1 = new TH1D(Form("histSample1_10M%d_%d",attn_idx,hole_number),title+" area ratio",100,0.80,1.20);
                auto histSampleCount2 = new TH2D(Form("histSample2_10M%d_%d",attn_idx,hole_number),title+" area ratio;sample-center-x (mm); sample-center-y (mm)",ndivx,xs1,xs2,ndivy,ys1,ys2);
                histSampleCount2 -> SetStats(0);
                histSampleCount2 -> GetZaxis() -> SetMaxDigits(6);
                histSampleCount2 -> GetZaxis() -> SetDecimals(1);
                for (auto ix=0; ix<ndivx; ++ix)
                {
                    double x1 = xs1 + ix*(xs2-xs1)/ndivx;
                    for (auto iy=0; iy<ndivy; ++iy)
                    {
                        double y1 = ys1 + iy*(ys2-ys1)/ndivy;

                        double total = 0;
                        for (auto point : points) {
                            double x2 = point.x();
                            double y2 = point.y();
                            double value = CircleIntersectionArea(x1, y1, sample_radius, x2, y2, hole_radius);
                            total += value;
                        }
                        total = total / (TMath::Pi()*sample_radius*sample_radius);
                        double countRatio = total/attn_factor;
                        histSampleCount2 -> SetBinContent(ix+1,iy+1,countRatio);
                        histSampleCount1 -> Fill(countRatio);
                        //cout << setw(3) << count << setw(10) << x1 << setw(10) << y1 << setw(15) << total << endl;

                        if (ix==0 && iy==0)
                        {
                            graphCircle0 -> SetPoint(graphCircle0->GetN(),x1,y1);
                            for (auto i=0; i<=100; ++i)
                                graphCircle1 -> SetPoint(graphCircle1->GetN(), sample_radius*cos(i*TMath::Pi()/50)+x1, sample_radius*sin(i*TMath::Pi()/50)+y1);
                        }
                        else
                            graphSimCenter -> SetPoint(graphSimCenter->GetN(),x1,y1);
                        count++;
                    }
                }
                graphSimCenterRange -> SetLineColor(kGreen);
                graphCircle0 -> SetMarkerStyle(20);
                graphCircle0 -> SetMarkerSize(0.6);
                graphCircle0 -> SetMarkerColor(kBlue);
                graphCircle1 -> SetLineColor(kBlue);
                graphSimCenter -> SetMarkerStyle(20);
                graphSimCenter -> SetMarkerSize(0.6);
                graphSimCenter -> SetMarkerColor(kRed);
                draw1 -> Add(graphSimCenterRange);
                draw1 -> Add(graphCircle0);
                draw1 -> Add(graphCircle1);
                draw1 -> Add(graphCircle0);
                draw1 -> Add(graphCircle1);
                draw2 -> Add(histSampleCount2);
                draw3 -> Add(histSampleCount1);
            }
        }
    }

    top -> Draw();
}

double CircleIntersectionArea(double x1, double y1, double r1, double x2, double y2, double r2)
{
    double d = std::sqrt((x2 - x1) * (x2 - x1) + (y2 - y1) * (y2 - y1));

    if (d >= r1 + r2) {
        return 0.0;
    }

    if (d <= std::abs(r1 - r2)) {
        double smallerRadius = std::min(r1, r2);
        return M_PI * smallerRadius * smallerRadius;
    }

    double r1Squared = r1 * r1;
    double r2Squared = r2 * r2;

    double angle1 = std::acos((d * d + r1Squared - r2Squared) / (2 * d * r1));
    double angle2 = std::acos((d * d + r2Squared - r1Squared) / (2 * d * r2));

    double triangleArea = 0.5 * std::sqrt((-d + r1 + r2) * (d + r1 - r2) * (d - r1 + r2) * (d + r1 + r2));

    double segmentArea1 = r1Squared * angle1;
    double segmentArea2 = r2Squared * angle2;

    return segmentArea1 + segmentArea2 - triangleArea;
}
