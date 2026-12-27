clear all 

radius = 0.011;
width = 1.83e-3;
nturns = 17.5;
fc = 5e9; 

helixantenna = helix('Radius',radius,'Width',width,'Turns',nturns,...
    'TiltAxis',[0,1,0],'Tilt',90);
% show(helixantenna)

%pattern(helixantenna,fc,[-180:180],0,...
%     'Type','powerdb')


%Full Array 
c = physconst('LightSpeed');
elemspacing = 0.4*c/fc;
nElements = 24;
array2 = phased.ULA('Element',helixantenna,'NumElements',nElements,...
    'ElementSpacing',elemspacing,'Taper',taylorwin(nElements)');

pattern(array2,fc,[-180:180],0,'PropagationSpeed',c,...
        'Type','powerdb')
disp('full pattern printed')