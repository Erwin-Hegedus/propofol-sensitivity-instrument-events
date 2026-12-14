function make_figures
%MAKE_FIGURES The simulation figures of the paper from the traces of RUN_PAPER,
%   one IFAC column wide (8.4 cm), vector PDF in figures/. The representative
%   patient figures need results/pid_041.mat, the amplitude figure all patients.
here = fileparts(mfilename('fullpath'));
out = fullfile(here,'figures'); if ~isfolder(out), mkdir(out); end
col = [0.16 0.47 0.84; 0.92 0.41 0.20]; sty = {'--','-'}; fs = 7; c = config();
tau = c.riseTime/log((c.E0-c.BISref)/(c.BISband-c.BISref));   % induction reference
R = load(fullfile(here,'results','pid_041.mat'));
P = @(s,e) pick_case(R,s,'realistic',e,20);

% Representative patient (41), dBIS walk vs events, C50P x1.8 at 15 min (a) and
% haemorrhage, C50P 1.3-fold down from 26 to 56 min (b)
f = figure('Units','centimeters','Position',[2 2 8.4 8],'Color','w','Visible','off');
tl = tiledlayout(f,3,2,'TileSpacing','tight','Padding','compact');
lab = {'BIS','C_{50P}, \mug/mL','d_{BIS}, BIS'}; ax = gobjects(3,2); gry = [0.8 0.8 0.8];
ttl = {{'(a) change between','stimulations'},{'(b) haemorrhage',''}};
VV = {{P('step','dBIS walk'), P('step','events')}, {P('haemorrhage','dBIS walk'), P('haemorrhage','events')}};
for s = 1:2
    V = VV{s}; t = V{1}.t/60;
    [d,ev] = stimulation(V{1}.t,'realistic',41);
    for i = 1:3
        a = axes_(tl,fs,(i-1)*2+s); ax(i,s) = a;
        for e = 1:numel(ev), xline(a,ev(e).t/60,'-','Color',gry,'LineWidth',0.5); end
        switch i
            case 1, ht = plot(a,t,c.BISref+(c.E0-c.BISref)*exp(-V{1}.t/tau),'k:','LineWidth',1);
                    h = lines_(a,t,V,@(L) L.y(:,1),col,sty); ylim(a,[30 100]);
            case 2, hr = plot(a,t,V{2}.C50Ptrue,'k','LineWidth',1.1);
                    lines_(a,t,V,@(L) L.th(:,1),col,sty);
            case 3, hs = plot(a,t,d(:,1),'Color',[0.45 0.45 0.45],'LineWidth',0.8);
                    lines_(a,t,V,@(L) L.th(:,7),col,sty);
        end
        xlim(a,[0 57]);
        if s == 1, ylabel(a,lab{i}); end
        if i == 1, title(a,ttl{s},'FontWeight','normal'); end
        if i == 3, xlabel(a,'time, min'); else, a.XTickLabel = []; end
    end
end
for i = 1:3                                       % same y scale left and right
    y = [ylim(ax(i,1)) ylim(ax(i,2))]; set(ax(i,:),'YLim',[min(y) max(y)]);
    ax(i,2).YTickLabel = [];
end
lg = legend(ax(1,1),[h ht hr hs],{'d_{BIS} walk','events','reference','true C_{50P}','true stimulus'}, ...
    'Orientation','horizontal','Box','off','FontSize',fs,'NumColumns',3);
lg.Layout.Tile = 'north';
exportgraphics(f,fullfile(out,'fig_e3.pdf'),'ContentType','vector'); close(f);

% Event handling around the first short stimulation, patient 41,
% constant C50P
V = {P('constant','dBIS walk'), P('constant','events')}; ts = V{1}.t; t = ts/60;
[d,ev] = stimulation(ts,'realistic',41); tw = [9 13.5];
evw = [ev.t]/60; evw = evw(evw >= tw(1) & evw <= tw(2));
is = find(V{2}.solve); hact = ts - ts(is(max(1,cumsum(V{2}.solve))));
f = figure('Units','centimeters','Position',[2 2 8.4 5.4],'Color','w','Visible','off');
tl = tiledlayout(f,2,1,'TileSpacing','tight','Padding','compact');
a1 = axes_(tl,fs); a2 = axes_(tl,fs);
for a = [a1 a2], for e = evw, xline(a,e,'-','Color',[0.8 0.8 0.8],'LineWidth',0.5); end, end
hs = plot(a1,t,d(:,1),'Color',[0.45 0.45 0.45],'LineWidth',0.8);
h = lines_(a1,t,V,@(L) L.th(:,7),col,sty);
ylabel(a1,'d_{BIS}, BIS'); a1.XTickLabel = [];
yline(a2,c.Tc,'k--','Alpha',0.4);
plot(a2,t,hact,'Color',col(2,:),'LineWidth',0.8);
ie = is(min(abs(ts(is)/60 - evw),[],2) < 1/60);
plot(a2,ts(ie)/60,zeros(size(ie)),'v','Color',col(2,:),'MarkerFaceColor',col(2,:),'MarkerSize',4);
ylabel(a2,'h_{act}, s'); xlabel(a2,'time, min'); ylim(a2,[-1.5 17]);
set([a1 a2],'XLim',tw);
lg = legend(a1,[h hs],{'without events','with events','true stimulus'}, ...
    'Orientation','horizontal','Box','off','FontSize',fs,'NumColumns',3);
lg.Layout.Tile = 'north';
exportgraphics(f,fullfile(out,'fig_events.pdf'),'ContentType','vector'); close(f);

% C50P estimation error against the amplitude, realistic profile,
% median and IQR over patients
fl = dir(fullfile(here,'results','pid_*.mat'));
amp = [1.13 5 10 20]; scen = {'constant','step','haemorrhage'}; est = {'dBIS walk','log r walk','events'};
e = nan(numel(fl),3,3,numel(amp));                % patient x estimator x scenario x amplitude
for i = 1:numel(fl)
    Ri = load(fullfile(fl(i).folder,fl(i).name));
    for j = 1:3, for m = 1:3, for k = 1:numel(amp)
        e(i,m,j,k) = c50_error(pick_case(Ri,scen{j},'realistic',est{m},amp(k)),scen{j});
    end, end, end
end
Q = prctile(e,[25 50 75],1);
ttl = {{'(a) constant','sensitivity'},{'(b) change between','stimulations'},{'(c) haemorrhage',''}};
cm = [0.16 0.47 0.84; 0.45 0.45 0.45; 0.92 0.41 0.20]; mk = {'s','^','o'};
f = figure('Units','centimeters','Position',[2 2 8.4 4.4],'Color','w','Visible','off');
tl = tiledlayout(f,1,3,'TileSpacing','compact','Padding','compact'); hb = gobjects(1,3);
for j = 1:3
    ax = nexttile(tl); hold(ax,'on'); box(ax,'on');
    set(ax,'FontSize',fs,'YScale','log','TickLength',[0.02 0.02]);
    for m = 1:3
        y = squeeze(Q(2,m,j,:)); lo = y - squeeze(Q(1,m,j,:)); hi = squeeze(Q(3,m,j,:)) - y;
        hb(m) = errorbar(ax,1:numel(amp),y,lo,hi,['-' mk{m}],'Color',cm(m,:),'MarkerFaceColor',cm(m,:), ...
            'MarkerSize',3,'LineWidth',0.9,'CapSize',2);
    end
    xlim(ax,[0.6 numel(amp)+0.4]); ylim(ax,[0.5 400]); xticks(ax,1:numel(amp)); xticklabels(ax,{'1','5','10','20'});
    yticks(ax,[1 10 100]); yticklabels(ax,{'1','10','100'});
    title(ax,ttl{j},'FontWeight','normal','FontSize',fs);
    if j > 1, ax.YTickLabel = []; else, ylabel(ax,'C_{50P} estimation error, %'); end
end
xlabel(tl,'stimulation amplitude, BIS','FontSize',fs);
lg = legend(hb,{'d_{BIS} walk','log r walk','events'}, ...
    'Orientation','horizontal','Box','off','FontSize',fs,'NumColumns',3);
lg.Layout.Tile = 'north';
exportgraphics(f,fullfile(out,'fig_sweep.pdf'),'ContentType','vector'); close(f);
end

function ax = axes_(tl,fs,n)
if nargin < 3, ax = nexttile(tl); else, ax = nexttile(tl,n); end
hold(ax,'on'); grid(ax,'on'); ax.GridAlpha = 0.12; ax.Box = 'off'; ax.FontSize = fs;
end

function h = lines_(ax,t,V,get,col,sty)
h = gobjects(1,2);
for a = 1:2, h(a) = plot(ax,t,get(V{a}),sty{a},'Color',col(a,:),'LineWidth',1); end
end
