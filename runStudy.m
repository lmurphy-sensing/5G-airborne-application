function results = runStudy(includeHelix)
% Press Run for ten figures, followed by solver exports when available.
% runStudy(false) skips the slower Antenna Toolbox computations.
if nargin == 0, includeHelix = exist('helix','class') == 8; end
root = fileparts(mfilename('fullpath'));
out = fullfile(root,'results','publication');
if ~isfolder(out), mkdir(out); end
c = 299792458;
N = 24;
pitch = 0.4*c/5e9;
freq = [3 3.4 4.8 5];
% Four-term Taylor coefficients, 30 dB design. No toolbox needed.
n = (0:N-1)'-(N-1)/2;
m = 1:3;
a = acosh(10^(30/20))/pi;
z2 = 16*(a^2+(m-.5).^2)/(a^2+3.5^2);
w = ones(N,1);
for j = m
    w = w + (-1)^(j+1)*prod(1-j^2./z2)/prod(1-j^2./m(m~=j).^2)*cos(2*pi*j*n/N);
end
weights = [ones(N,1),w];
angles = (-9000:9000)/100;
x = ((0:N-1)'-(N-1)/2)*pitch;
data = zeros(2*numel(freq),4);
for i = 1:numel(freq)
    k = 2*pi*freq(i)*1e9/c;
    response = weights.' * exp(1i*k*x*sind(angles));
    level = 20*log10(max(abs(response)./sum(weights,1).',1e-12));
    assert(max(abs(level(:,angles==0))) < 1e-8)
    assert(max(abs(level-fliplr(level)),[],'all') < 1e-6)
    for t = 1:2
        y = level(t,angles>=0);
        edge = find(y<=-3,1);
        trough = find(diff(y)>0,1);
        assert(~isempty(trough) && edge<trough,'Incomplete main lobe')
        data(2*i-2+t,:) = [freq(i),t,2*(edge-1)/100,max(y(trough:end))];
    end
    writematrix([angles.',level.'],fullfile(out,sprintf('cut_%gGHz.csv',freq(i))))
end
results = array2table(data,'VariableNames', ...
    {'GHz','WeightID','Width_deg','PeakSidelobe_dB'});
writetable(results,fullfile(out,'metrics.csv'))
ref = readmatrix(fullfile(root,'reference.csv'),'NumHeaderLines',1);
assert(isequal(size(data),size(ref)) && all(abs(data-ref)<=[1e-8 0 .021 .05],'all'), ...
    'Results differ from the bundled 24-element reference.')
disp(results)
% Freeze the R2026b geometry defaults used by the original course script.
u = linspace(0,2*pi*17.5,1401);
wire = [1+35*u/(2*pi);11*cos(u);11*sin(u)]; % mm
circle = linspace(0,2*pi,181);
startPlot(1,'Helix geometry | dimensions in mm')
plot3(wire(1,:),wire(2,:),wire(3,:),'LineWidth',1.6)
plot3(zeros(size(circle)),75*cos(circle),75*sin(circle),'LineWidth',1.6)
axis equal; view(25,20); xlabel('Axial x (mm)'); ylabel('y (mm)'); zlabel('z (mm)')
publishPlot(out,'01-geometry')
startPlot(2,'End view | overlapping ground planes')
for center = x.'*1000
    plot(center+75*cos(circle),75*sin(circle),'Color',[.77 .79 .82])
    plot(center+11*cos(circle),11*sin(circle),'Color',[0 .32 .55],'LineWidth',1.6)
end
axis equal; xlabel('Element center axis y (mm)'); ylabel('z (mm)')
publishPlot(out,'02-layout')

% Earlier R2026b zero-elevation solution, frozen for offline reproduction.
savedCut = readmatrix(fullfile(root,'original','helix_5GHz.csv'),'NumHeaderLines',1);
startPlot(3,'Helix and array | archived 5 GHz azimuth cuts')
plot(savedCut(:,1),savedCut(:,2),'LineWidth',2)
plot(savedCut(:,1),savedCut(:,3),'--','LineWidth',1.5)
legend('Helix','Array','Location','best')
axis([-180 180 -50 1]); labels('Azimuth (degrees)')
publishPlot(out,'03-element')
[aa,ee] = meshgrid(-180:1:180,-90:1:90);
v = cosd(ee).*sind(aa);
af = reshape(abs(w.'*exp(1i*k*x*v(:).'))/sum(w),size(v));
dB = max(-40,dbRel(af));
[X,Y,Z] = sph2cart(deg2rad(aa),deg2rad(ee),1+dB/40);
startPlot(4,'3D Taylor array factor | 5 GHz')
surf(X,Y,Z,dB,'EdgeColor','none'); axis equal; view(35,25)
xlabel('x'); ylabel('y'); zlabel('z'); colormap(parula)
cb = colorbar; cb.Label.String = 'Relative level (dB)'; clim([-40 0])
publishPlot(out,'04-array')
startPlot(5,'Broadside array factor | 5 GHz')
pair(angles,level); axis([-30 30 -50 2]); labels('Angle from broadside (degrees)')
publishPlot(out,'05-tapers')
startPlot(6,'Pointing tolerance | 5 GHz')
pair(angles,level); axis([0 5 -16 1]); labels('Pointing error (degrees)')
yline(-3,':','HandleVisibility','off')
publishPlot(out,'06-pointing')
startPlot(7,'Beamwidth at fixed physical spacing')
pair(freq,reshape(data(:,3),2,[])); axis([3 5 4 12]); xticks(freq)
xlabel('Frequency (GHz)'); ylabel('Full width at -3 dB (degrees)')
publishPlot(out,'07-width')
startPlot(8,'Phase steering | 5 GHz, Taylor')
for steer = [-30 0 30]
    response = abs(w.'*exp(1i*k*x*(sind(angles)-sind(steer))));
    plot(angles,dbRel(response),'LineWidth',1.7,'DisplayName',sprintf('%+d deg',steer))
end
axis([-65 65 -45 2]); labels('Azimuth (degrees)'); legend('Location','southoutside','Orientation','horizontal')
publishPlot(out,'08-steering')
fGHz = 3:.1:5;
startPlot(9,'Reference loads only | no antenna data')
for R = [50 100]
    loadZ = R+1i*2*pi*fGHz; % 1 nH series inductance
    plot(fGHz,20*log10(abs((loadZ-50)./(loadZ+50))),'LineWidth',2,...
        'DisplayName',sprintf('%d ohm + 1 nH',R))
end
yline(-10,':','HandleVisibility','off'); legend('Location','best')
xlabel('Frequency (GHz)'); ylabel('S_{11} (dB)')
publishPlot(out,'09-reference')
km = 0:.05:30;
loss = 20*log10(4*pi*1e3*hypot(km,3)*5e9/c);
startPlot(10,'Illustrative downlink | 3 km altitude, 5 GHz')
plot(km,30-loss,'LineWidth',2)
plot(km,30-loss-2.38,'--','LineWidth',2)
legend('Aligned','3 deg error, Taylor','Location','best')
xlabel('Horizontal distance (km)'); ylabel('Received power (dBm)')
publishPlot(out,'10-link')
fprintf('Saved figures in %s\n',out)
baseNames = {'01-geometry','02-layout','03-element','04-array','05-tapers',...
    '06-pointing','07-width','08-steering','09-reference','10-link'};
for name = baseNames
    for ext = [".fig" ".png" ".pdf"]
        file = fullfile(out,string(name{1})+ext);
        assert(isfile(file),'Missing figure export: %s',file)
    end
end
fprintf('Verified all 30 base figure files.\n')
if includeHelix
    try
        solveElement(freq,fGHz,pitch,w,out)
    catch err
        warning('Optional solver stopped. Base figures saved. %s',err.message)
    end

else
    fprintf('Solver skipped. Figure 9 shows reference loads only.\n')
end
end

function solveElement(freq,fGHz,pitch,w,out)
h = helix('Radius',.011,'Width',1.83e-3,'Turns',17.5,'Spacing',.035,...
    'GroundPlaneRadius',.075,'FeedStubHeight',.001,'TiltAxis',[0 1 0],'Tilt',90);
writelines(string(evalc('ver; disp(h)')),fullfile(out,'configuration.txt'))
warning('Ground planes overlap. The array is an ideal pattern model only.')
try
    Z = impedance(h,fGHz*1e9);
    S = 20*log10(abs((Z-50)./(Z+50)));
    writematrix([fGHz(:),real(Z(:)),imag(Z(:)),S(:)],fullfile(out,'impedance.csv'))
    startPlot(9,'Isolated helix | 50 ohm port')
    plot(fGHz,S,'-o','LineWidth',2); yline(-10,':')
    xlabel('Frequency (GHz)'); ylabel('S_{11} (dB)')
    publishPlot(out,'09-solved')
    paper = fullfile(fileparts(fileparts(out)),'paper');
    if isfolder(paper)
        copyfile(fullfile(out,'09-solved.pdf'),fullfile(paper,'09-solved.pdf'))
    end
catch err
    warning('Impedance sweep unavailable: %s',err.message)
end
az = -180:180;
for f = fliplr(freq)
    singleDB = pattern(h,f*1e9,az,0,'Type','powerdb');
    singleDB = singleDB(:)-max(singleDB(:));
    writematrix([az.',singleDB],fullfile(out,sprintf('element_%gGHz.csv',f)))
    if f == 5
        startPlot(3,'Isolated helix | solved 5 GHz cut')
        plot(az,singleDB,'LineWidth',2); labels('Azimuth (degrees)')
        publishPlot(out,'03-solved')
    end
    if exist('phased.ULA','class') == 8
        arr = phased.ULA('Element',h,'NumElements',numel(w),'ElementSpacing',pitch,'Taper',w.');
        d = pattern(arr,f*1e9,az,0,'Type','powerdb');
        cuts = table(az.',singleDB,d(:)-max(d(:)),'VariableNames', ...
            {'Azimuth_deg','ElementRelative_dB','ArrayRelative_dB'});
        writetable(cuts,fullfile(out,sprintf('helix_%gGHz.csv',f)))
        if f == 5
            startPlot(4,'Helix array | 5 GHz pattern multiplication')
            pattern(arr,f*1e9,'Type','powerdb')
            publishPlot(out,'04-solved')
        end
    end
end
end

function y = dbRel(x)
y = 20*log10(max(x/max(x(:)),1e-12));
end
function startPlot(id,name)
figure('Visible','on','WindowStyle','normal','Name',sprintf('%02d  %s',id,name),'NumberTitle','off',...
    'Color','w','Position',[80+12*id 100 850 475]);
ax = axes('FontName','Arial','FontSize',14,'Color','w','XColor','k','YColor','k','ZColor','k');
hold(ax,'on'); grid(ax,'on'); box(ax,'on')
colororder(ax,[.06 .34 .58;.78 .27 .04;.04 .48 .39])
title(ax,name,'Color','k')
end
function pair(a,y)
plot(a,y(1,:),'LineWidth',2); plot(a,y(2,:),'--','LineWidth',2)
legend('Uniform','Taylor','Location','best')
end
function labels(name)
xlabel(name); ylabel('Relative level (dB)')
end
function publishPlot(out,name)
fig = gcf;
drawnow limitrate nocallbacks
kind = 'vector';
if startsWith(name,'04'), kind = 'image'; end
if strcmp(kind,'image')
    exportgraphics(fig,fullfile(out,[name '.pdf']),'ContentType','image','Resolution',450,'BackgroundColor','white')
else
    exportgraphics(fig,fullfile(out,[name '.pdf']),'ContentType','vector','BackgroundColor','white')
end
exportgraphics(fig,fullfile(out,[name '.png']),'Resolution',450,'BackgroundColor','white')
savefig(fig,fullfile(out,[name '.fig']))
end


