clear all
addpath(genpath('\\vs03\vs03-vandc-2\Object_attention\Shapes\_code\code_utils'));

monkey = 'monkeyN';

animals_dir = '\\vs03\vs03-vandc-2\Object_attention\Shapes\_stims\_old\Animals\';
RFs_array = ['\\vs03\vs03-vandc-2\Object_attention\Shapes\_stims\',monkey,'\RFs\'];
imgList = dir(fullfile(animals_dir,'*.png'));
imgList = {imgList(:).name};
th = 6.5; % min cone will be ~0.5dva in diameter
% gc_conditions = [2,4,6,8];
gc_conditions = [2,4,6];
arrays = [2,3,4,5,8,9,10,101];
arrays_notsel = 3;
HX = 1024/2;
HY = 768/2;
dist_2nd_cues = 7*25;
rgb{1} = [.6 .6 .7];
rgb{2} = [.6 .62 .47];
temp_filename = ['\\vs03\vs03-vandc-2\Object_attention\Shapes\_stims\',monkey,'\_temps\TEMP_shapes_fixed.mat'];

if exist(temp_filename,'file') == 2
    load(temp_filename)
    arrays(arrays<array) = [];
    loaded = 1;
    if c > 1
        loaded_c = c;
    else
        loaded_c = 1;
        fix_i = 0;
    end
else
    pic_count_f = zeros([1 length(imgList)]);
    all_coords = [];
    loaded_c = 0;
    loaded = 0;
    fix_i = 0;
end

% first, let's get the stimuli, compute the growth-cones and pick the cues
% then, let's get the RFs, look for good positions and resize/translate the stimuli
tetha = 0:pi/180:2*pi;
for array = arrays
    disp(['%%% %%% Array ',num2str(array)])
    clear temp_cents array_RF_x array_RF_y array_RF_sz best_sizes
    if ~ismember(array,arrays_notsel)
        load([RFs_array,'array',num2str(array),'_good_rfs_selection.mat'])
        temp_cents = nanmedian([centrex(fin_goods);centrey(fin_goods)],2);
        array_RF_x  = temp_cents(1);
        array_RF_y  = temp_cents(2);
        array_RF_radius  = median(mean([szx(fin_goods);szy(fin_goods)]))/2;
    else
        load([RFs_array,'array',num2str(array),'_good_rfs.mat'])
        temp_cents = nanmedian([centrex;centrey],2);
        array_RF_x  = temp_cents(1);
        array_RF_y  = temp_cents(2);
        array_RF_radius  = median(mean([szx;szy]))/2;
    end
    name_array = ['array_',num2str(array)];
    for c = 1:length(gc_conditions)
        if c >= loaded_c
            cones = gc_conditions(c);
            disp(['%%% Cone ',num2str(cones)])
            name_c = ['cones_',num2str(cones)];
            if ~loaded
                z = 1;
                i = 1;
            else
                loaded = 0;
            end
            is_notok = 1;
            while i <=length(imgList)
                if fix_i ~= 0
                    i = fix_i;
                end
                min_temp = 3;
                if pic_count_f(i) < min_temp
                    if is_notok == 1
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
                        disp('pause')
                        pause
                    end
                    vars = [s(1),s(2),t_1(1),t_1(2)]';
                    figure('Position', [0 50 1000 950])
                    [cost,costs,coords] = cost_cue_selection_shapes_fixed(vars,cones,dist_2nd_cues,gc_graph,all_centers,all_radii,X,Y,array_RF_x,array_RF_y,array_RF_radius,HX,HY,tetha,1);
                    
                    is_notok = input(['...not ok? [1 = new F; 3 = new params; 7 = new C]']);
                    if isempty(is_notok)
                        if ~isempty(coords)
                            close all
                            pic_count_f(i) = pic_count_f(i)+1;
                            coords.area_fig = bwarea(I);
                            coords.idx_fig = i;
                            if c == length(gc_conditions)
                                fix_i = 0;
                            else
                                fix_i = i;
                            end
                            i = 100;
                            is_notok = 1;
                            % make stimuli and plot them
                            p = 1;
                            figure;
                            for flip = 1%:2
                                clear X_fig Y_fig X_back X_back bw_fig_fix bw_back_fix
                                if flip == 1
                                    X_fig = double(coords.X_fig);
                                    Y_fig = double(coords.Y_fig);
                                else
                                    X_fig = double(coords.X_fig_flip);
                                    Y_fig = double(coords.Y_fig_flip);
                                end
                                bw_fig_fix = poly2mask(X_fig+HX,HY-Y_fig,HY*2,HX*2);
                                for col = 1:2
                                    clear col_fig col_back
                                    if col == 1
                                        col_fig = rgb{1};
                                        col_back = rgb{2};
                                    else
                                        col_fig = rgb{2};
                                        col_back = rgb{1};
                                    end
                                    clear bw_fig bw_back fig_temp back_temp final
                                    bw_fig = bw_fig_fix;
                                    fig_temp = double(cat(3, bw_fig.*col_fig(1), bw_fig.*col_fig(2), bw_fig.*col_fig(3)));
                                    final = fig_temp ;
                                    coords.stims{flip,col} = final;
                                    subplot(2,2,p)
                                    imshow(final);
                                    set(gca,'DataAspectRatio', [1 1 1]);
                                    p = p+1;
                                end
                            end
                            pause
                            
                            all_coords.(name_array).(name_c){z} = coords;
                            z = z+1;
                            disp('Done!')
                        end
                    elseif is_notok == 1
                        close all
                        i = i+1;
                    elseif is_notok == 3
                        new_point = sum(input(['...new point? [1 = 1st; 2 = 2nd]']));
                        if new_point == 1
                            close all
                            plot(X,Y,'k','LineWidth',2)
                            hold on
                            viscircles(all_centers,all_radii);
                            set(gca,'DataAspectRatio', [1 1 1]);
                            axis off
                            title('Pick the 1st cue');
                            [s(1),s(2)] = getpts;
                        elseif new_point == 2
                            close all
                            plot(X,Y,'k','LineWidth',2)
                            hold on
                            viscircles(all_centers,all_radii);
                            scatter(s(1),s(2),'filled')
                            set(gca,'DataAspectRatio', [1 1 1]);
                            axis off
                            title('Pick the 2nd cue - 1st path');
                            [t_1(1),t_1(2)] = getpts;
                        end
                        close all
                    elseif is_notok == 7
                        close all
                        fix_i = i;
                        i = 100;
                        is_notok = 1;
                    end
                    disp('pause')
                    if z > 1
                        save(temp_filename,'*','-v7.3');
                    end
                    pause
                else
                    i=i+1;
                end
            end
        end
        if c == length(gc_conditions)
            loaded_c = 0;
        end
    end
end
