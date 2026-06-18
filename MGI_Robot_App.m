%% =====================================================================
%  MGI ROBOT 3-DDL - APPLICATION DOUBLE INTERFACE
%  Symbole theta : char(952) dans les uicontrol et axes
%  Apparence academique - fond clair - Times New Roman
%  SYNTAXE : aucun char() hors de crochets []
%% =====================================================================

function MGI_Robot_App()
    clc; close all;

    %% Symboles
    TH  = char(952);   % theta
    DEG = char(176);   % degre

    %% Donnees (38 points)
    data = [
      0.8,  10.7,  7.25,   15,  90,  90;
      2.1,  10.4,  7.3,    20,  90,  90;
      3.8,  9.45,  7.4,    30,  90,  90;
      5.6,  8,     7.4,    40,  90,  90;
      6.75, 6.5,   7.4,    50,  90,  90;
      7.8,  4.75,  7.4,    60,  90,  90;
      8.4,  3.2,   7.45,   70,  90,  90;
      8.8,  1.4,   7.5,    80,  90,  90;
      8.85, -0.5,  7.6,    90,  90,  90;
      8.65, -2.2,  7.7,   100,  90,  90;
      8.15, -4,    7.7,   110,  90,  90;
      7.45, -5.6,  7.7,   120,  90,  90;
      6.5,  -7.15, 7.8,   130,  90,  90;
      5.2,  -8.6,  7.9,   140,  90,  90;
      3.8,  -9.65, 7.95,  150,  90,  90;
      1.8,  -10.8, 7.9,   160,  90,  90;
      3.25, 13.85, 5.1,    20, 130,  90;
      5.6,  12.6,  5.1,    30, 130,  90;
      7.8,  10.75, 5.2,    40, 130,  90;
      9.45, 9,     5.3,    50, 130,  90;
     10.95, 6.5,   5.35,   60, 130,  90;
     11.75, 4.4,   5.4,    70, 130,  90;
     12.25, 2.35,  5.55,   80, 130,  90;
     12.5, -0.25,  5.7,    90, 130,  90;
     12.25, -2.5,  5.7,   100, 130,  90;
     11.65, -4.7,  5.75,  110, 130,  90;
     13.15, 8.65,  8.4,    55, 130, 130;
     14.3,  6.05,  8.55,   66, 130, 130;
     15.05, 3.5,   8.6,    75, 130, 130;
     15.4,  0.85,  8.7,    85, 130, 130;
     15.3,  -1.75, 8.8,    95, 130, 130;
     14.8,  -4.75, 8.85,  105, 130, 130;
     14,    -7.1,  8.9,   115, 130, 130;
     12.4,  -10,   9,     125, 130, 130;
      6.9,  9.4,   9.3,    40, 100, 150;
      8.3,  7.7,   9.35,   50, 100, 150;
     10.85, -0.3,  9.7,    90, 100, 150;
     10.6,  -2.5,  9.75,  100, 100, 150;
    ];

    X=data(:,1); Y=data(:,2); Z=data(:,3);
    T1=data(:,4); T2=data(:,5); T3=data(:,6);

    %% Modele polynomial degre 2
    PHI=[ones(size(X)),X,Y,Z,X.^2,Y.^2,Z.^2,X.*Y,X.*Z,Y.*Z];
    A1=PHI\T1; A2=PHI\T2; A3=PHI\T3;

    phi_q       = @(xq,yq,zq)[1,xq,yq,zq,xq^2,yq^2,zq^2,xq*yq,xq*zq,yq*zq];
    predict_mgi = @(xq,yq,zq) deal(phi_q(xq,yq,zq)*A1, ...
                                    phi_q(xq,yq,zq)*A2, ...
                                    phi_q(xq,yq,zq)*A3);
    T1p=PHI*A1; T2p=PHI*A2; T3p=PHI*A3;

    L1=5.0; L2=9.0; L3=5.0;

    %% Figure principale
    fig = figure('Name','MGI Robot 3-DDL', ...
        'NumberTitle','off','Color',[0.95 0.96 0.98], ...
        'Units','normalized','Position',[0.02 0.04 0.96 0.92], ...
        'MenuBar','none','ToolBar','figure');

    titreApp = ['  MGI Robot 3-DDL  ' char(8212) ...
                '  Modele Geometrique Inverse' ...
                '  par Regression Polynomiale (degre 2)'];
    annotation(fig,'textbox',[0 0.946 1 0.054], ...
        'String',titreApp, ...
        'FontName','Times New Roman','FontSize',13,'FontWeight','bold', ...
        'Color',[0.10 0.18 0.45],'EdgeColor','none', ...
        'BackgroundColor',[0.86 0.90 0.96],'HorizontalAlignment','left');

    tg = uitabgroup(fig,'Units','normalized','Position',[0 0 1 0.946]);
    tab1 = uitab(tg,'Title','   Validation & Graphiques   ', ...
        'BackgroundColor',[0.95 0.96 0.98],'ForegroundColor',[0.10 0.18 0.45]);
    tab2 = uitab(tg,'Title','   Espace de Travail Interactif   ', ...
        'BackgroundColor',[0.95 0.96 0.98],'ForegroundColor',[0.10 0.18 0.45]);

    build_tab1(tab1, T1,T2,T3, T1p,T2p,T3p, A1,A2,A3);
    build_tab2(tab2, predict_mgi, A1,A2,A3, X,Y,Z,T1,T2,T3, L1,L2,L3);
end


%% ================================================================
%%  TAB 1 - VALIDATION & GRAPHIQUES
%% ================================================================
function build_tab1(parent, T1,T2,T3, T1p,T2p,T3p, A1,A2,A3)

    TH   = char(952);
    DEG  = char(176);
    R2   = char(178);
    DASH = char(8212);
    FONT = 'Times New Roman';
    cBlu=[0.12 0.32 0.65]; cRed=[0.72 0.14 0.14]; cOcr=[0.68 0.44 0.00];
    cBg=[1 1 1]; cTxt=[0.06 0.06 0.06]; cGrid=[0.82 0.84 0.88];
    FSax=10; FStit=11; FSleg=9;

    err1=T1-T1p; err2=T2-T2p; err3=T3-T3p;
    rmse=@(e)sqrt(mean(e.^2));
    r2fn=@(T,Tp)1-sum((T-Tp).^2)/sum((T-mean(T)).^2);

    %% Panneau metriques
    titrePanel = ['  Indicateurs de performance ' DASH ' Modele de regression polynomiale'];
    pM = uipanel(parent,'Title',titrePanel, ...
        'Units','normalized','Position',[0.01 0.88 0.98 0.11], ...
        'BackgroundColor',[0.92 0.94 0.99],'ForegroundColor',[0.10 0.18 0.45], ...
        'FontName',FONT,'FontSize',10,'FontWeight','bold', ...
        'BorderType','line','HighlightColor',[0.10 0.18 0.45]);

    errs_all = {err1,err2,err3};
    T_all    = {T1,T2,T3};
    Tp_all   = {T1p,T2p,T3p};
    for k=1:3
        s = [TH num2str(k) '  ' DASH '  RMSE : ' ...
             sprintf('%.4f',rmse(errs_all{k})) ' ' DEG ...
             '   |   Erreur max : ' ...
             sprintf('%.4f',max(abs(errs_all{k}))) ' ' DEG ...
             '   |   R' R2 ' : ' ...
             sprintf('%.6f',r2fn(T_all{k},Tp_all{k}))];
        uicontrol(pM,'Style','text','String',s, ...
            'Units','normalized','Position',[0.01 1-(k*0.33) 0.98 0.30], ...
            'BackgroundColor',[0.92 0.94 0.99],'ForegroundColor',cTxt, ...
            'FontName',FONT,'FontSize',10,'HorizontalAlignment','left');
    end

    %% Graphiques comparaison (haut)
    titlesC = { ...
        [TH '1 (base) : valeurs mesurees vs predites par le modele'], ...
        [TH '2 (epaule) : valeurs mesurees vs predites par le modele'], ...
        [TH '3 (coude) : valeurs mesurees vs predites par le modele']};
    ylabC = {[TH '1  (' DEG ')'], [TH '2  (' DEG ')'], [TH '3  (' DEG ')']};
    vrais={T1,T2,T3}; predts={T1p,T2p,T3p};

    for k=1:3
        ax=axes(parent,'Units','normalized', ...
            'Position',[0.045+(k-1)*0.325, 0.46, 0.295, 0.405], ...
            'Color',cBg,'XColor',cTxt,'YColor',cTxt, ...
            'GridColor',cGrid,'GridAlpha',1,'Box','on', ...
            'FontName',FONT,'FontSize',FSax,'LineWidth',0.8);
        hold(ax,'on'); grid(ax,'on');
        plot(ax,vrais{k},'o-','Color',cBlu,'LineWidth',1.4,'MarkerSize',4, ...
             'MarkerFaceColor',cBlu,'DisplayName','Valeur mesuree');
        plot(ax,predts{k},'s--','Color',cRed,'LineWidth',1.4,'MarkerSize',4, ...
             'MarkerFaceColor',cRed,'DisplayName','Valeur predite');
        lg=legend(ax,'Location','best','FontSize',FSleg,'FontName',FONT);
        lg.Box='on'; lg.EdgeColor=[0.65 0.65 0.65];
        xlabel(ax,'Indice du point apprentissage  (-)', ...
               'FontName',FONT,'FontSize',FSax,'Color',cTxt);
        ylabel(ax,ylabC{k},'FontName',FONT,'FontSize',FSax,'FontWeight','bold','Color',cTxt);
        title(ax,titlesC{k},'FontName',FONT,'FontSize',FStit,'FontWeight','bold', ...
              'Color',[0.10 0.18 0.45]);
    end

    %% Graphiques residus (bas)
    DEL  = char(916);
    ylabR = {[DEL TH '1  (' DEG ')'], [DEL TH '2  (' DEG ')'], [DEL TH '3  (' DEG ')']};
    titlesR = { ...
        ['Residus ' TH '1  :  ecart mesure ' DASH ' predit'], ...
        ['Residus ' TH '2  :  ecart mesure ' DASH ' predit'], ...
        ['Residus ' TH '3  :  ecart mesure ' DASH ' predit']};

    for k=1:3
        ax2=axes(parent,'Units','normalized', ...
            'Position',[0.045+(k-1)*0.325, 0.045, 0.295, 0.375], ...
            'Color',cBg,'XColor',cTxt,'YColor',cTxt, ...
            'GridColor',cGrid,'GridAlpha',1,'Box','on', ...
            'FontName',FONT,'FontSize',FSax,'LineWidth',0.8);
        hold(ax2,'on'); grid(ax2,'on');
        stem(ax2,errs_all{k},'filled','Color',cOcr,'MarkerFaceColor',cOcr, ...
             'MarkerSize',4,'LineWidth',1.0,'DisplayName','Residu');
        yline(ax2,0,'k-','LineWidth',1.2,'DisplayName','Zero');
        yline(ax2, rmse(errs_all{k}),'--','Color',cRed,'LineWidth',1.1,'DisplayName','+RMSE');
        yline(ax2,-rmse(errs_all{k}),'--','Color',cRed,'LineWidth',1.1,'DisplayName','-RMSE');
        lg2=legend(ax2,'Location','best','FontSize',FSleg,'FontName',FONT);
        lg2.Box='on'; lg2.EdgeColor=[0.65 0.65 0.65];
        xlabel(ax2,'Indice du point apprentissage  (-)', ...
               'FontName',FONT,'FontSize',FSax,'Color',cTxt);
        ylabel(ax2,ylabR{k},'FontName',FONT,'FontSize',FSax,'FontWeight','bold','Color',cTxt);
        title(ax2,titlesR{k},'FontName',FONT,'FontSize',FStit,'FontWeight','bold', ...
              'Color',[0.50 0.28 0.00]);
    end
end


%% ================================================================
%%  TAB 2 - ESPACE DE TRAVAIL INTERACTIF
%% ================================================================
function build_tab2(parent, predict_mgi, A1,A2,A3, X,Y,Z,T1,T2,T3, L1,L2,L3)

    TH   = char(952);
    DEG  = char(176);
    DASH = char(8212);
    FONT = 'Times New Roman';
    cPan=[0.93 0.95 0.99]; cHdr=[0.10 0.18 0.45];
    cGrn=[0.05 0.48 0.22]; cOcr=[0.62 0.40 0.00]; cRed=[0.70 0.12 0.12];

    %% Panneau GAUCHE
    titreCtrl = ['  Saisie des coordonnees  &  Controle'];
    pCtrl = uipanel(parent,'Title',titreCtrl, ...
        'Units','normalized','Position',[0.00 0.00 0.28 1.00], ...
        'BackgroundColor',cPan,'ForegroundColor',cHdr, ...
        'FontName',FONT,'FontSize',10,'FontWeight','bold', ...
        'BorderType','line','HighlightColor',cHdr);

    lbl_sec(pCtrl,'COORDONNEES CIBLES  (cm)', 0.935, FONT);

    lbls={'x  (cm)','y  (cm)','z  (cm)'}; defs={15,0,9.4};
    tags={'eX','eY','eZ'}; ypos=[0.845,0.775,0.705];
    for k=1:3
        uicontrol(pCtrl,'Style','text','String',lbls{k}, ...
            'Units','normalized','Position',[0.03 ypos(k) 0.28 0.048], ...
            'BackgroundColor',cPan,'ForegroundColor',[0.12 0.12 0.12], ...
            'FontName',FONT,'FontSize',10,'HorizontalAlignment','left');
        uicontrol(pCtrl,'Style','edit','String',num2str(defs{k}), ...
            'Units','normalized','Position',[0.32 ypos(k)+0.004 0.64 0.048], ...
            'Tag',tags{k},'BackgroundColor',[1 1 1],'ForegroundColor',cHdr, ...
            'FontName',FONT,'FontSize',12,'FontWeight','bold');
    end

    uicontrol(pCtrl,'Style','pushbutton','String','Calculer le MGI  >', ...
        'Units','normalized','Position',[0.04 0.618 0.92 0.068], ...
        'BackgroundColor',cHdr,'ForegroundColor',[1 1 1], ...
        'FontName',FONT,'FontSize',11,'FontWeight','bold', ...
        'Callback',@(~,~)btn_calculer(parent,pCtrl,predict_mgi,L1,L2,L3));

    %% Angles interpolés
    lbl_sec(pCtrl,'ANGLES ARTICULAIRES INTERPOLES', 0.578, FONT);

    noms_th = { ...
        [TH '1  ' DASH '  Articulation 1  (base)'], ...
        [TH '2  ' DASH '  Articulation 2  (epaule)'], ...
        [TH '3  ' DASH '  Articulation 3  (coude)']};
    tagsTh={'rT1','rT2','rT3'};
    yposR=[0.490, 0.405, 0.320];
    for k=1:3
        uicontrol(pCtrl,'Style','text','String',noms_th{k}, ...
            'Units','normalized','Position',[0.03 yposR(k)+0.022 0.93 0.055], ...
            'BackgroundColor',cPan,'ForegroundColor',[0.22 0.22 0.22], ...
            'FontName',FONT,'FontSize',9,'HorizontalAlignment','left');
        uicontrol(pCtrl,'Style','text','String','---', ...
            'Units','normalized','Position',[0.30 yposR(k) 0.67 0.070], ...
            'Tag',tagsTh{k}, ...
            'BackgroundColor',[0.90 0.94 1.00],'ForegroundColor',cGrn, ...
            'FontName',FONT,'FontSize',14,'FontWeight','bold', ...
            'HorizontalAlignment','right');
    end

    %% Verification MGD
    lbl_sec(pCtrl,'VERIFICATION PAR MGD', 0.285, FONT);
    uicontrol(pCtrl,'Style','text','String','Erreur de position  (cm) :', ...
        'Units','normalized','Position',[0.03 0.218 0.65 0.048], ...
        'BackgroundColor',cPan,'ForegroundColor',[0.22 0.22 0.22], ...
        'FontName',FONT,'FontSize',9,'HorizontalAlignment','left');
    uicontrol(pCtrl,'Style','text','String','---', ...
        'Units','normalized','Position',[0.48 0.212 0.49 0.052], ...
        'Tag','rErr','BackgroundColor',[0.98 0.96 0.88],'ForegroundColor',cOcr, ...
        'FontName',FONT,'FontSize',12,'FontWeight','bold','HorizontalAlignment','right');

    %% Trajectoire
    lbl_sec(pCtrl,'PLANIFICATION DE TRAJECTOIRE', 0.170, FONT);
    uicontrol(pCtrl,'Style','text','String','Nombre de points :', ...
        'Units','normalized','Position',[0.03 0.108 0.55 0.048], ...
        'BackgroundColor',cPan,'ForegroundColor',[0.22 0.22 0.22], ...
        'FontName',FONT,'FontSize',9,'HorizontalAlignment','left');
    uicontrol(pCtrl,'Style','edit','String','15', ...
        'Units','normalized','Position',[0.60 0.110 0.36 0.048], ...
        'Tag','eNpts','BackgroundColor',[1 1 1],'ForegroundColor',cOcr, ...
        'FontName',FONT,'FontSize',11,'FontWeight','bold');
    uicontrol(pCtrl,'Style','pushbutton', ...
        'String','Trajectoire vers le point  (0, 0, 8)  >', ...
        'Units','normalized','Position',[0.04 0.028 0.92 0.068], ...
        'BackgroundColor',[0.42 0.25 0.05],'ForegroundColor',[1 1 1], ...
        'FontName',FONT,'FontSize',9,'FontWeight','bold', ...
        'Callback',@(~,~)btn_trajectoire(parent,pCtrl,predict_mgi,L1,L2,L3));

    %% Axe 3D
    axWS = axes(parent,'Units','normalized', ...
        'Position',[0.290 0.510 0.430 0.465], ...
        'Color',[1 1 1], ...
        'XColor',[0.08 0.08 0.08],'YColor',[0.08 0.08 0.08],'ZColor',[0.08 0.08 0.08], ...
        'GridColor',[0.80 0.82 0.87],'GridAlpha',1.0,'Box','on', ...
        'FontName',FONT,'FontSize',10,'LineWidth',0.8,'Tag','axWS');
    hold(axWS,'on'); grid(axWS,'on'); view(axWS,135,25);

    xlabel(axWS,'Position  x  (cm)','FontName',FONT,'FontSize',10,'FontWeight','bold');
    ylabel(axWS,'Position  y  (cm)','FontName',FONT,'FontSize',10,'FontWeight','bold');
    zlabel(axWS,'Position  z  (cm)','FontName',FONT,'FontSize',10,'FontWeight','bold');
    titreWS = ['Espace de travail atteignable  ' DASH '  colore par ' TH '1'];
    title(axWS,titreWS,'FontName',FONT,'FontSize',11,'FontWeight','bold','Color',cHdr);

    scatter3(axWS,X,Y,Z,55,T1,'filled', ...
             'MarkerEdgeColor',[0.35 0.35 0.35],'LineWidth',0.5);
    colormap(axWS,'jet');
    cb=colorbar(axWS);
    cb.Label.String    = ['Angle ' TH '1  (base)  (' DEG ')'];
    cb.Label.FontName  = FONT;
    cb.Label.FontSize  = 10;
    cb.Label.FontWeight= 'bold';
    cb.FontName=FONT; cb.FontSize=9;

    hTarget=plot3(axWS,0,0,0,'p','Color',cRed,'MarkerSize',16, ...
                  'MarkerFaceColor',cRed,'LineWidth',1.5);
    setappdata(parent,'hTarget',hTarget);
    setappdata(parent,'axWS',axWS);

    %% Axe Jacobien
    axSens=axes(parent,'Units','normalized', ...
        'Position',[0.290 0.045 0.430 0.430], ...
        'Color',[1 1 1],'XColor',[0.08 0.08 0.08],'YColor',[0.08 0.08 0.08], ...
        'GridColor',[0.80 0.82 0.87],'GridAlpha',1.0,'Box','on', ...
        'FontName',FONT,'FontSize',10,'LineWidth',0.8,'Tag','axSens');
    hold(axSens,'on'); grid(axSens,'on');
    xlabel(axSens,'Direction de perturbation cartesienne', ...
           'FontName',FONT,'FontSize',10,'FontWeight','bold');
    ylabel(axSens,['Sensibilite  d' TH '/dp  (' DEG '/cm)'], ...
           'FontName',FONT,'FontSize',10,'FontWeight','bold');
    title(axSens,['Analyse de sensibilite locale  ' DASH '  Jacobien numerique'], ...
          'FontName',FONT,'FontSize',11,'FontWeight','bold','Color',[0.45 0.27 0.00]);
    setappdata(parent,'axSens',axSens);

    %% Panneau DROITE
    titreRight = ['  Analyse Avancee  &  Export'];
    pRight = uipanel(parent,'Title',titreRight, ...
        'Units','normalized','Position',[0.730 0.00 0.270 1.00], ...
        'BackgroundColor',cPan,'ForegroundColor',cOcr, ...
        'FontName',FONT,'FontSize',10,'FontWeight','bold', ...
        'BorderType','line','HighlightColor',cOcr);

    %% Jacobien
    lbl_sec(pRight,['MATRICE JACOBIENNE NUMERIQUE  J  (3' char(215) '3)'],0.960,FONT);
    uicontrol(pRight,'Style','text', ...
        'String',['    d' TH '/dx          d' TH '/dy          d' TH '/dz'], ...
        'Units','normalized','Position',[0.02 0.895 0.96 0.058], ...
        'BackgroundColor',cPan,'ForegroundColor',[0.15 0.38 0.15], ...
        'FontName','Courier New','FontSize',8,'HorizontalAlignment','left');
    for k=1:3
        uicontrol(pRight,'Style','text','String','  ---', ...
            'Tag',sprintf('jRow%d',k), ...
            'Units','normalized','Position',[0.02 0.900-k*0.062 0.96 0.056], ...
            'BackgroundColor',[0.94 0.98 0.94],'ForegroundColor',[0.05 0.35 0.14], ...
            'FontName','Courier New','FontSize',8,'HorizontalAlignment','left');
    end

    %% Conditionnement
    lbl_sec(pRight,['CONDITIONNEMENT  ' char(954) '(J)'],0.672,FONT);
    uicontrol(pRight,'Style','text','String','cond(J) = ---', ...
        'Tag','rCond','Units','normalized','Position',[0.03 0.608 0.94 0.058], ...
        'BackgroundColor',[0.97 0.93 0.99],'ForegroundColor',[0.38 0.10 0.52], ...
        'FontName',FONT,'FontSize',11,'FontWeight','bold','HorizontalAlignment','left');

    %% Coefficients
    lbl_sec(pRight,'COEFFICIENTS DU MODELE POLYNOMIAL',0.565,FONT);
    termes={'1','x','y','z','x^2','y^2','z^2','xy','xz','yz'};
    tblStr=sprintf('  %-6s  %10s  %10s  %10s\n','Terme','A1','A2','A3');
    tblStr=[tblStr,sprintf('  %s\n',repmat('-',1,42))];
    for k=1:10
        tblStr=[tblStr,sprintf('  %-6s  %+10.4f  %+10.4f  %+10.4f\n', ...
            termes{k},A1(k),A2(k),A3(k))];
    end
    uicontrol(pRight,'Style','text','String',tblStr, ...
        'Units','normalized','Position',[0.01 0.225 0.98 0.330], ...
        'BackgroundColor',cPan,'ForegroundColor',[0.10 0.10 0.28], ...
        'FontName','Courier New','FontSize',7.8,'HorizontalAlignment','left');

    %% Boutons Export
    lbl_sec(pRight,'EXPORT DES RESULTATS',0.205,FONT);

    uicontrol(pRight,'Style','pushbutton','String','Exporter en CSV', ...
        'Units','normalized','Position',[0.04 0.132 0.92 0.060], ...
        'BackgroundColor',[0.07 0.38 0.16],'ForegroundColor',[1 1 1], ...
        'FontName',FONT,'FontSize',10,'FontWeight','bold', ...
        'Callback',@(~,~)export_csv(parent,predict_mgi,X,Y,Z,T1,T2,T3));

    uicontrol(pRight,'Style','pushbutton', ...
        'String',['Exporter Excel  ' DASH '  Coefficients  A1, A2, A3'], ...
        'Units','normalized','Position',[0.04 0.065 0.92 0.060], ...
        'BackgroundColor',[0.10 0.22 0.48],'ForegroundColor',[1 1 1], ...
        'FontName',FONT,'FontSize',9,'FontWeight','bold', ...
        'Callback',@(~,~)export_excel_coefficients(A1,A2,A3,X,Y,Z,T1,T2,T3));

    uicontrol(pRight,'Style','pushbutton','String','Rapport Console', ...
        'Units','normalized','Position',[0.04 0.006 0.92 0.052], ...
        'BackgroundColor',[0.26 0.26 0.26],'ForegroundColor',[1 1 1], ...
        'FontName',FONT,'FontSize',9,'FontWeight','bold', ...
        'Callback',@(~,~)rapport_console(A1,A2,A3,X,Y,Z,T1,T2,T3));

    btn_calculer(parent, pCtrl, predict_mgi, L1, L2, L3);
end


%% ================================================================
%%  CALLBACK - CALCULER MGI
%% ================================================================
function btn_calculer(parent, pCtrl, predict_mgi, L1, L2, L3)
    TH   = char(952);
    DEG  = char(176);
    FONT = 'Times New Roman';

    xq=str2double(get(findobj(pCtrl,'Tag','eX'),'String'));
    yq=str2double(get(findobj(pCtrl,'Tag','eY'),'String'));
    zq=str2double(get(findobj(pCtrl,'Tag','eZ'),'String'));
    if any(isnan([xq yq zq]))
        set(findobj(pCtrl,'Tag','rT1'),'String','ERREUR'); return;
    end

    [t1,t2,t3]=predict_mgi(xq,yq,zq);
    set(findobj(pCtrl,'Tag','rT1'),'String',[sprintf('%.2f',t1) ' ' DEG]);
    set(findobj(pCtrl,'Tag','rT2'),'String',[sprintf('%.2f',t2) ' ' DEG]);
    set(findobj(pCtrl,'Tag','rT3'),'String',[sprintf('%.2f',t3) ' ' DEG]);

    [xf,yf,zf]=mgd_robot(t1,t2,t3,L1,L2,L3);
    errPos=norm([xf-xq,yf-yq,zf-zq]);
    col=select_color(errPos,0.5,2.0);
    set(findobj(pCtrl,'Tag','rErr'), ...
        'String',[sprintf('%.4f',errPos) '  cm'],'ForegroundColor',col);

    hT=getappdata(parent,'hTarget');
    if ~isempty(hT)&&isvalid(hT), set(hT,'XData',xq,'YData',yq,'ZData',zq); end

    %% Jacobien numerique
    h=0.01; J=zeros(3,3);
    for cj=1:3
        dp=zeros(1,3); dp(cj)=h;
        [a1p,a2p,a3p]=predict_mgi(xq+dp(1),yq+dp(2),zq+dp(3));
        [a1m,a2m,a3m]=predict_mgi(xq-dp(1),yq-dp(2),zq-dp(3));
        J(:,cj)=([a1p;a2p;a3p]-[a1m;a2m;a3m])/(2*h);
    end
    for k=1:3
        s=[TH num2str(k) ' :   ' sprintf('%+9.4f',J(k,1)) ...
           '    ' sprintf('%+9.4f',J(k,2)) ...
           '    ' sprintf('%+9.4f',J(k,3))];
        set(findobj(parent,'Tag',sprintf('jRow%d',k)),'String',s);
    end

    condJ=cond(J);
    if condJ>1e6,      cc=[0.70 0.10 0.10];
    elseif condJ>1e3,  cc=[0.62 0.40 0.00];
    else,              cc=[0.05 0.44 0.20]; end
    set(findobj(parent,'Tag','rCond'), ...
        'String',['cond(J) = ' sprintf('%.3e',condJ)],'ForegroundColor',cc);

    %% Graphique sensibilite
    axS=findobj(parent,'Tag','axSens');
    if ~isempty(axS)
        cla(axS);
        DEL   = char(916);
        comps = {[DEL 'x'],[DEL 'y'],[DEL 'z']};
        xp=1:3; bw=0.22;
        cBars=[0.12 0.32 0.65; 0.70 0.14 0.14; 0.08 0.46 0.22];
        for k=1:3
            bar(axS,xp+(k-2)*bw*1.15,J(k,:)',bw, ...
                'FaceColor',cBars(k,:),'EdgeColor',[0.28 0.28 0.28], ...
                'FaceAlpha',0.90,'LineWidth',0.5);
        end
        axS.XTick=1:3; axS.XTickLabel=comps;
        axS.XColor=[0.08 0.08 0.08]; axS.YColor=[0.08 0.08 0.08];
        axS.FontName=FONT; axS.FontSize=10;
        axS.GridColor=[0.80 0.82 0.87]; axS.GridAlpha=1.0;
        yline(axS,0,'k-','LineWidth',0.8);

        legend(axS, ...
            [TH '1  (base)'],[TH '2  (epaule)'],[TH '3  (coude)'], ...
            'FontName',FONT,'FontSize',9,'Location','best', ...
            'Box','on','EdgeColor',[0.65 0.65 0.65]);

        titreSens = ['Sensibilite locale en  P = (' ...
                     sprintf('%.2f',xq) ',  ' ...
                     sprintf('%.2f',yq) ',  ' ...
                     sprintf('%.2f',zq) ')  cm'];
        title(axS,titreSens,'FontName',FONT,'FontSize',11,'FontWeight','bold', ...
              'Color',[0.44 0.26 0.00]);
        xlabel(axS,'Direction de perturbation cartesienne', ...
               'FontName',FONT,'FontSize',10,'FontWeight','bold');
        ylabel(axS,['d' TH '/dp  (' char(176) '/cm)'], ...
               'FontName',FONT,'FontSize',10,'FontWeight','bold');
        grid(axS,'on');
    end
end


%% ================================================================
%%  CALLBACK - TRAJECTOIRE LINEAIRE
%% ================================================================
function btn_trajectoire(parent, pCtrl, predict_mgi, L1, L2, L3)
    TH   = char(952);
    DEG  = char(176);
    DASH = char(8212);
    FONT = 'Times New Roman';
    cBlu=[0.12 0.32 0.65]; cRed=[0.70 0.14 0.14]; cGrn=[0.08 0.48 0.22];
    cBg=[1 1 1]; cTxt=[0.08 0.08 0.08]; cGrid=[0.80 0.82 0.87];

    xq=str2double(get(findobj(pCtrl,'Tag','eX'),'String'));
    yq=str2double(get(findobj(pCtrl,'Tag','eY'),'String'));
    zq=str2double(get(findobj(pCtrl,'Tag','eZ'),'String'));
    Np=str2double(get(findobj(pCtrl,'Tag','eNpts'),'String'));
    if isnan(Np)||Np<2, Np=15; end

    x0=0; y0=0; z0=8;
    tv=linspace(0,1,Np);
    Xtr=xq+(x0-xq)*tv; Ytr=yq+(y0-yq)*tv; Ztr=zq+(z0-zq)*tv;
    T1tr=zeros(1,Np); T2tr=T1tr; T3tr=T1tr;
    for i=1:Np
        [T1tr(i),T2tr(i),T3tr(i)]=predict_mgi(Xtr(i),Ytr(i),Ztr(i));
    end

    figT=figure('Name','Planification de trajectoire lineaire', ...
        'Color',[0.95 0.96 0.98],'NumberTitle','off', ...
        'Units','normalized','Position',[0.05 0.07 0.88 0.82]);
    figure(figT);

    %% 3D
    ax3=subplot(2,3,[1,2,4,5]);
    set(ax3,'Color',cBg,'XColor',cTxt,'YColor',cTxt,'ZColor',cTxt, ...
        'GridColor',cGrid,'GridAlpha',1,'Box','on', ...
        'FontName',FONT,'FontSize',10,'LineWidth',0.8);
    hold(ax3,'on'); grid(ax3,'on'); view(ax3,135,25);
    plot3(ax3,Xtr,Ytr,Ztr,'-','Color',[0.55 0.55 0.55],'LineWidth',1.2);
    scatter3(ax3,Xtr,Ytr,Ztr,40,linspace(0,1,Np),'filled', ...
             'MarkerEdgeColor',[0.3 0.3 0.3],'LineWidth',0.4);
    plot3(ax3,xq,yq,zq,'o','Color',cBlu,'MarkerSize',12,'MarkerFaceColor',cBlu, ...
         'DisplayName','Point de depart');
    plot3(ax3,x0,y0,z0,'s','Color',cGrn,'MarkerSize',12,'MarkerFaceColor',cGrn, ...
         'DisplayName','Point arrivee (0,0,8)');
    colormap(ax3,'parula');
    cb3=colorbar(ax3);
    cb3.Label.String   = 'Parametre de chemin  t  (adimensionnel)';
    cb3.Label.FontName = FONT;
    cb3.Label.FontSize = 10;
    cb3.Label.FontWeight = 'bold';
    cb3.FontName=FONT; cb3.FontSize=9;
    xlabel(ax3,'x  (cm)','FontName',FONT,'FontSize',10,'FontWeight','bold');
    ylabel(ax3,'y  (cm)','FontName',FONT,'FontSize',10,'FontWeight','bold');
    zlabel(ax3,'z  (cm)','FontName',FONT,'FontSize',10,'FontWeight','bold');
    title(ax3,'Trajectoire lineaire dans l''espace cartesien', ...
          'FontName',FONT,'FontSize',12,'FontWeight','bold','Color',[0.10 0.18 0.45]);
    legend(ax3,'Location','best','FontName',FONT,'FontSize',9,'Box','on');

    %% Angles
    axA=subplot(2,3,3);
    set(axA,'Color',cBg,'XColor',cTxt,'YColor',cTxt, ...
        'GridColor',cGrid,'GridAlpha',1,'Box','on', ...
        'FontName',FONT,'FontSize',10,'LineWidth',0.8);
    hold(axA,'on'); grid(axA,'on');
    plot(axA,tv,T1tr,'-', 'Color',cBlu,'LineWidth',2.0,'DisplayName',[TH '1  (base)']);
    plot(axA,tv,T2tr,'--','Color',cRed,'LineWidth',2.0,'DisplayName',[TH '2  (epaule)']);
    plot(axA,tv,T3tr,':', 'Color',cGrn,'LineWidth',2.0,'DisplayName',[TH '3  (coude)']);
    xlabel(axA,'Parametre  t  (adimensionnel)', ...
           'FontName',FONT,'FontSize',10,'FontWeight','bold');
    ylabel(axA,['Angle  ' TH 'k  (' DEG ')'], ...
           'FontName',FONT,'FontSize',10,'FontWeight','bold');
    title(axA,['Evolution des angles ' TH 'k(t)  le long de la trajectoire'], ...
          'FontName',FONT,'FontSize',11,'FontWeight','bold','Color',[0.10 0.18 0.45]);
    legend(axA,'Location','best','FontName',FONT,'FontSize',9,'Box','on');

    %% Vitesses
    axV=subplot(2,3,6);
    set(axV,'Color',cBg,'XColor',cTxt,'YColor',cTxt, ...
        'GridColor',cGrid,'GridAlpha',1,'Box','on', ...
        'FontName',FONT,'FontSize',10,'LineWidth',0.8);
    hold(axV,'on'); grid(axV,'on');
    dT1=gradient(T1tr); dT2=gradient(T2tr); dT3=gradient(T3tr);
    plot(axV,tv,dT1,'-', 'Color',cBlu,'LineWidth',2.0,'DisplayName',['d' TH '1/dt']);
    plot(axV,tv,dT2,'--','Color',cRed,'LineWidth',2.0,'DisplayName',['d' TH '2/dt']);
    plot(axV,tv,dT3,':', 'Color',cGrn,'LineWidth',2.0,'DisplayName',['d' TH '3/dt']);
    yline(axV,0,'k-','LineWidth',0.8);
    xlabel(axV,'Parametre  t  (adimensionnel)', ...
           'FontName',FONT,'FontSize',10,'FontWeight','bold');
    ylabel(axV,['d' TH 'k/dt  (' DEG '/pas)'], ...
           'FontName',FONT,'FontSize',10,'FontWeight','bold');
    title(axV,['Vitesses angulaires  d' TH 'k/dt(t)'], ...
          'FontName',FONT,'FontSize',11,'FontWeight','bold','Color',[0.44 0.26 0.00]);
    legend(axV,'Location','best','FontName',FONT,'FontSize',9,'Box','on');
end


%% ================================================================
%%  EXPORT CSV
%% ================================================================
function export_csv(parent, predict_mgi, X,Y,Z,T1,T2,T3)
    [fname,pname]=uiputfile('MGI_resultats.csv','Sauvegarder');
    if fname==0, return; end
    N=length(X); fid=fopen(fullfile(pname,fname),'w');
    fprintf(fid,'x,y,z,t1_reel,t2_reel,t3_reel,t1_pred,t2_pred,t3_pred,err1,err2,err3\n');
    for k=1:N
        [t1p,t2p,t3p]=predict_mgi(X(k),Y(k),Z(k));
        fprintf(fid,'%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f\n', ...
            X(k),Y(k),Z(k),T1(k),T2(k),T3(k),t1p,t2p,t3p, ...
            T1(k)-t1p,T2(k)-t2p,T3(k)-t3p);
    end
    fclose(fid);
    msgbox(['Fichier exporte : ' fullfile(pname,fname)],'Export CSV','help');
end


%% ================================================================
%%  EXPORT EXCEL
%% ================================================================
function export_excel_coefficients(A1,A2,A3,X,Y,Z,T1,T2,T3)
    [fname,pname]=uiputfile('MGI_Coefficients_A1_A2_A3.xlsx','Sauvegarder');
    if fname==0, return; end
    filepath=fullfile(pname,fname);

    PHI=[ones(size(X)),X,Y,Z,X.^2,Y.^2,Z.^2,X.*Y,X.*Z,Y.*Z];
    T1p=PHI*A1; T2p=PHI*A2; T3p=PHI*A3;
    rmse=@(e)sqrt(mean(e.^2));
    r2fn=@(T,Tp)1-sum((T-Tp).^2)/sum((T-mean(T)).^2);
    N=length(X);

    termes={'1','x','y','z','x^2','y^2','z^2','xy','xz','yz'};
    descs={'Constante','Lineaire x','Lineaire y','Lineaire z', ...
           'Quadratique x2','Quadratique y2','Quadratique z2', ...
           'Croise xy','Croise xz','Croise yz'};

    h1={'MGI Robot 3-DDL - Coefficients Modele Polynomial (deg.2)','','','',''};
    h2={'theta(deg) = Sum Ak * phi_k(x,y,z)  |  10 termes  38 points','','','',''};
    bl={'','','','',''};
    ch={'Terme','Description','A1 (theta1)','A2 (theta2)','A3 (theta3)'};
    dc=cell(10,5);
    for k=1:10
        dc{k,1}=termes{k}; dc{k,2}=descs{k};
        dc{k,3}=A1(k); dc{k,4}=A2(k); dc{k,5}=A3(k);
    end
    ph={'','RMSE (deg)','Err.max (deg)','R2','N'};
    pd={'theta1 (Base)',   rmse(T1-T1p),max(abs(T1-T1p)),r2fn(T1,T1p),N;
        'theta2 (Epaule)', rmse(T2-T2p),max(abs(T2-T2p)),r2fn(T2,T2p),N;
        'theta3 (Coude)',  rmse(T3-T3p),max(abs(T3-T3p)),r2fn(T3,T3p),N};
    sh1=[h1;h2;bl;ch;dc;bl;{'PERFORMANCES','','','',''};ph;pd];

    ch2={'x','y','z','t1_reel','t2_reel','t3_reel', ...
         't1_predit','t2_predit','t3_predit','err_t1','err_t2','err_t3'};
    dp2=cell(N,12);
    for k=1:N
        dp2{k,1}=X(k); dp2{k,2}=Y(k); dp2{k,3}=Z(k);
        dp2{k,4}=T1(k); dp2{k,5}=T2(k); dp2{k,6}=T3(k);
        dp2{k,7}=T1p(k); dp2{k,8}=T2p(k); dp2{k,9}=T3p(k);
        dp2{k,10}=T1(k)-T1p(k); dp2{k,11}=T2(k)-T2p(k); dp2{k,12}=T3(k)-T3p(k);
    end
    sh2=[ch2;dp2];

    try
        writecell(sh1,filepath,'Sheet','Coefficients A1 A2 A3');
        writecell(sh2,filepath,'Sheet','Donnees et Predictions');
        msgbox(['Export Excel reussi : ' filepath],'Export','help');
    catch ME
        try
            xlswrite(filepath,sh1,'Coefficients A1 A2 A3');
            xlswrite(filepath,sh2,'Donnees et Predictions');
            msgbox(['Exporte : ' filepath],'Export','help');
        catch ME2
            errordlg(['Echec export. ' ME.message],'Erreur Export');
        end
    end
end


%% ================================================================
%%  RAPPORT CONSOLE
%% ================================================================
function rapport_console(A1,A2,A3,X,Y,Z,T1,T2,T3)
    PHI=[ones(size(X)),X,Y,Z,X.^2,Y.^2,Z.^2,X.*Y,X.*Z,Y.*Z];
    T1p=PHI*A1; T2p=PHI*A2; T3p=PHI*A3;
    rmse=@(e)sqrt(mean(e.^2));
    r2fn=@(T,Tp)1-sum((T-Tp).^2)/sum((T-mean(T)).^2);
    termes={'1','x','y','z','x^2','y^2','z^2','xy','xz','yz'};
    fprintf('\n=================================================================\n');
    fprintf('  RAPPORT MGI - Robot 3-DDL  (Regression Polynomiale deg. 2)\n');
    fprintf('=================================================================\n');
    fprintf('  Modele : theta(deg) = Sum ak*phi_k(x,y,z)  (10 termes)\n');
    fprintf('  Donnees : %d points\n',length(X));
    fprintf('-----------------------------------------------------------------\n');
    fprintf('  PERFORMANCES\n');
    fprintf('  theta1 : RMSE=%8.4f deg  Err.max=%8.4f deg  R2=%.6f\n', ...
        rmse(T1-T1p),max(abs(T1-T1p)),r2fn(T1,T1p));
    fprintf('  theta2 : RMSE=%8.4f deg  Err.max=%8.4f deg  R2=%.6f\n', ...
        rmse(T2-T2p),max(abs(T2-T2p)),r2fn(T2,T2p));
    fprintf('  theta3 : RMSE=%8.4f deg  Err.max=%8.4f deg  R2=%.6f\n', ...
        rmse(T3-T3p),max(abs(T3-T3p)),r2fn(T3,T3p));
    fprintf('-----------------------------------------------------------------\n');
    fprintf('  COEFFICIENTS\n');
    fprintf('  %-6s  %12s  %12s  %12s\n','Terme','A1','A2','A3');
    for k=1:10
        fprintf('  %-6s  %+12.5f  %+12.5f  %+12.5f\n',termes{k},A1(k),A2(k),A3(k));
    end
    fprintf('=================================================================\n\n');
end


%% ================================================================
%%  MGD
%% ================================================================
function [xf,yf,zf]=mgd_robot(t1d,t2d,t3d,L1,L2,L3)
    t1=deg2rad(t1d); t2=deg2rad(t2d); t3=deg2rad(t3d);
    Rz=@(a)[cos(a) -sin(a) 0;sin(a) cos(a) 0;0 0 1];
    Ry=@(a)[cos(a) 0 sin(a);0 1 0;-sin(a) 0 cos(a)];
    p1=Rz(t1)*[0;0;L1];
    p2=p1+L2*Rz(t1)*Ry(-(t2-pi/2))*[1;0;0];
    p3=p2+L3*Rz(t1)*Ry(-(t2+t3-pi))*[1;0;0];
    xf=p3(1); yf=p3(2); zf=p3(3);
end


%% ================================================================
%%  UTILITAIRES UI
%% ================================================================
function lbl_sec(parent, txt, ypos, FONT)
    uicontrol(parent,'Style','text','String',txt, ...
        'Units','normalized','Position',[0.02 ypos 0.96 0.030], ...
        'BackgroundColor',[0.76 0.83 0.94],'ForegroundColor',[0.08 0.16 0.42], ...
        'FontName',FONT,'FontSize',8,'FontWeight','bold','HorizontalAlignment','left');
end

function c=select_color(val,tok,twarn)
    if val<tok,       c=[0.05 0.50 0.20];
    elseif val<twarn, c=[0.60 0.40 0.00];
    else,             c=[0.70 0.10 0.10]; end
end