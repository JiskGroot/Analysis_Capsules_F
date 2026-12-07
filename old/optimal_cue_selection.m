% % clear all

animals_dir = '\\vs03\vs03-vandc-2\Object_attention\Shapes\_stims\Animals\';
RFs_array = '\\vs03\vs03-vandc-2\Object_attention\Shapes\_stims\';
imgList = dir(fullfile(animals_dir,['*.png' ]));
imgList = {imgList(:).name};
th = 6.5; % min cone will be ~0.5dva in diameter
gc_conditions = [2,4,6,8];
arrays = [1,2,3,4,5,8,9,10,101];
arrays_notsel = 3;
HX = 1024/2;
HY = 768/2;

% first, let's get the stimuli, compute the growth-cones and pick the cues
% then, let's get the RFs, look for good positions and resize/translate the stimuli
tetha = 0:pi/180:2*pi;
z = 1;
for array = 1%arrays
    clear temp_cents array_RF_x array_RF_y array_RF_sz best_sizes
    if ~ismember(array,arrays_notsel)
        load([RFs_array,'array',num2str(array),'_good_rfs_selection.mat'])
        temp_cents = nanmedian([centrex(fin_goods);centrey(fin_goods)],2);
        array_RF_x  = temp_cents(1);
        array_RF_y  = temp_cents(2);
        array_RF_sz  = median(mean([szx(fin_goods);szy(fin_goods)]));
    else
        load([RFs_array,'array',num2str(array),'_good_rfs.mat'])
        temp_cents = nanmedian([centrex;centrey],2);
        array_RF_x  = temp_cents(1);
        array_RF_y  = temp_cents(2);
        array_RF_sz  = median(mean([szx;szy]));
    end
    for i = 1:length(imgList)
        isok = 1;
        while str2mat(isok)
            I = imread([animals_dir,imgList{i}]);
            
            I = im2bw(I);
            I = flipdim(I,1);
            [all_centers, all_radii, X, Y] = growth_cones_filling(I,th,0);
            [gc_graph, A] = growth_cones_graph(I, all_centers, all_radii);
            
            close all
            plot(X,Y,'k','LineWidth',2)
            hold on
            viscircles(all_centers,all_radii);
            set(gca,'DataAspectRatio', [1 1 1]);
            axis off
            title('Pick the 1st cue');
            
            [s(1),s(2)] = getpts;
            close all
            
            plot(X,Y,'k','LineWidth',2)
            hold on
            viscircles(all_centers,all_radii);
            scatter(s(1),s(2),'filled')
            set(gca,'DataAspectRatio', [1 1 1]);
            axis off
            title('Pick the 2nd cue - 1st path');
            
            [t_1(1),t_1(2)] = getpts;
            close all
            
            
            for j = 1:length(imgList)
                if j ~= i
                    I2 = imread([animals_dir,imgList{j}]);
                    
                    I2 = im2bw(I2);
                    I2 = flipdim(I2,1);
                    
                    funcia_size = @(x) 100*(abs(bwarea(imresize(I2,x))-bwarea(I)));
                    scale_norm = fminsearch(funcia_size,bwarea(I)/bwarea(I2));
                    I2 = imresize(I2,scale_norm);
                    [~, ~, X2, Y2] = growth_cones_filling(I2,th,0);
                    
                    close all
                    plot(X,Y,'k','LineWidth',2)
                    hold on
                    plot(X2,Y2,'b','LineWidth',2)
                    scatter(s(1),s(2),'filled')
                    scatter(t_1(1),t_1(2),'filled')
                    set(gca,'DataAspectRatio', [1 1 1]);
                    axis off
                    title('Pick the 2nd cue - 2nd path');
                    
                    [t_2(1),t_2(2)] = getpts;
                    close all
                    
                    init_optim_vars = [s(1),s(2),t_1(1),t_1(2),t_2(1),t_2(2),10,10]';
%                     init_optim_vars = [s(1),s(2),t_1(1),t_1(2),-10,-10]';
                    funcia = @(x) (cost_cue_selection(x,2,25*3,gc_graph,all_centers,all_radii,X,Y,X2,Y2,array_RF_x,array_RF_y,array_RF_sz,HX,HY,tetha,1));
%                     vars = fminsearch(funcia,init_optim_vars);

                    options = optimoptions('fminunc','MaxFunctionEvaluations',10);
                    options.DiffMinChange = 100;
                    vars = fminunc(funcia,init_optim_vars,options);

                    options = optimoptions('fminunc','MaxFunctionEvaluations',30);
                    options.DiffMinChange = 10;
                    vars = fminunc(funcia,vars,options);
%                     vars = fminsearch(funcia,vars);
%                                         
%                     options = optimoptions('fminunc','MaxFunctionEvaluations',100);
% %                     options.DiffMinChange = 10;
%                     vars = fminunc(funcia,vars,options);
                    vars = fminsearch(funcia,vars);

                                        
                    figure
                    [cost,costs,coords] = cost_cue_selection(vars,4,25*10,gc_graph,all_centers,all_radii,X,Y,X2,Y2,array_RF_x,array_RF_y,array_RF_sz,HX,HY,tetha,1);
                    pause
                    
                end
            end
        end
    end
end
