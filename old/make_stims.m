clear all
addpath(genpath('\\vs03\vs03-vandc-2\Object_attention\Shapes\_code\code_utils'));

monkey = 'monkeyN';

animals_dir = '\\vs03\vs03-vandc-2\Object_attention\Shapes\_stims\_old\Animals\';
RFs_array = ['\\vs03\vs03-vandc-2\Object_attention\Shapes\_stims\',monkey,'\RFs\'];
imgList = dir(fullfile(animals_dir,['*.png' ]));
imgList = {imgList(:).name};
th = 6.5; % min cone will be ~0.5dva in diameter
gc_conditions = [2,4,6,8];
arrays = [1,2,3,4,5,8,9,10,101];
arrays_notsel = 3;
HX = 1024/2;
HY = 768/2;
dist_2nd_cues = 7*25;
rgb{1} = [.6 .6 .7];
rgb{2} = [.6 .62 .47];
temp_filename = ['\\vs03\vs03-vandc-2\Object_attention\Shapes\_stims\',monkey,'\_temps\TEMP.mat'];

if exist(temp_filename,'file') == 2
    load(temp_filename)
    arrays(arrays<array) = [];
    loaded = 1;
    if c > 1
        loaded_c = c;
        num_iters = 4-c;
    end
else
    pic_count_f = zeros([1 length(imgList)]);
    pic_count_b = zeros([1 length(imgList)]);
    all_coords = [];
    x_shift = 0;
    y_shift = 0;
    loaded_c = 0;
    loaded = 0;
    flip_back = 0;
    rot_back = 0;
    scale_ = 0;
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
        array_RF_sz  = median(mean([szx(fin_goods);szy(fin_goods)]));
    else
        load([RFs_array,'array',num2str(array),'_good_rfs.mat'])
        temp_cents = nanmedian([centrex;centrey],2);
        array_RF_x  = temp_cents(1);
        array_RF_y  = temp_cents(2);
        array_RF_sz  = median(mean([szx;szy]));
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
                j = 1;
            else
                loaded = 0;
            end
            while i <=length(imgList)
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
                if isempty(is_notok) || is_notok == 1
                    j = 1;
                end
                disp('pause')
                pause
                while j <=length(imgList)
                    is_notok = [];
                    if j ~= i
                        I2 = imread([animals_dir,imgList{j}]);
                        I2 = im2bw(I2);
                        I2 = flipdim(I2,1);
                        
                        funcia_size = @(x) 100*(abs(bwarea(imresize(I2,x))-bwarea(I)));
                        scale_norm = fminsearch(funcia_size,bwarea(I)/bwarea(I2));
                        I2 = imresize(I2,scale_norm);
                        [~, ~, X2, Y2] = growth_cones_filling(I2,th,0);
                        
                        vars = [s(1),s(2),t_1(1),t_1(2),x_shift,y_shift,flip_back,rot_back,scale_]';
                        figure('Position', [0 50 1000 950])
                        [cost,costs,coords] = cost_cue_selection(vars,cones,dist_2nd_cues,gc_graph,all_centers,all_radii,X,Y,X2,Y2,array_RF_x,array_RF_y,array_RF_sz,HX,HY,tetha,1);
                        
                        is_notok = input(['...not ok? [1 = new F; 2 = new B; 3 = new params; 4 = flip B; 5 = rot B; 6 = sc B; 7 = new C]']);
                        if isempty(is_notok)
                            if ~isempty(coords)
                                close all
                                pic_count_f(i) = pic_count_f(i)+1;
                                pic_count_b(j) = pic_count_b(j)+1;
                                coords.area_fig = bwarea(I);
                                coords.area_back = bwarea(I2);
                                coords.idx_fig = i;
                                coords.idx_back = j;
                                x_shift = 0;
                                y_shift = 0;
                                i = i+1;
                                j = 100;
                                
                                % make stimuli and plot them
                                p = 1;
                                figure;
                                for flip = 1:2
                                    clear X_fig Y_fig X_back X_back bw_fig_fix bw_back_fix
                                    if flip == 1
                                        X_fig = double(coords.X_fig);
                                        Y_fig = double(coords.Y_fig);
                                        X_back = double(coords.X_back);
                                        Y_back = double(coords.Y_back);
                                    else
                                        X_fig = double(coords.X_fig_flip);
                                        Y_fig = double(coords.Y_fig_flip);
                                        X_back = double(coords.X_back_flip);
                                        Y_back = double(coords.Y_back_flip);
                                    end
                                    bw_fig_fix = poly2mask(X_fig+HX,HY-Y_fig,HY*2,HX*2);
                                    bw_back_fix = poly2mask(X_back+HX,HY-Y_back,HY*2,HX*2);
                                    for col = 1:2
                                        clear col_fig col_back
                                        if col == 1
                                            col_fig = rgb{1};
                                            col_back = rgb{2};
                                        else
                                            col_fig = rgb{2};
                                            col_back = rgb{1};
                                        end
                                        for fg = 1:2
                                            clear bw_fig bw_back fig_temp back_temp final
                                            bw_fig = bw_fig_fix;
                                            bw_back = bw_back_fix;
                                            if fg == 1
                                                bw_fig(bw_back) = 0;
                                            else
                                                bw_back(bw_fig) = 0;
                                            end
                                            fig_temp = double(cat(3, bw_fig.*col_fig(1), bw_fig.*col_fig(2), bw_fig.*col_fig(3)));
                                            back_temp = double(cat(3, bw_back.*col_back(1), bw_back.*col_back(2), bw_back.*col_back(3)));
                                            final = fig_temp + back_temp;
                                            final(final == 0) = .5;
                                            coords.stims{flip,col,fg} = final;
                                            subplot(4,2,p)
                                            imshow(final);
                                            set(gca,'DataAspectRatio', [1 1 1]);
                                            p = p+1;
                                        end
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
                            j = 100;
                            x_shift = 0;
                            y_shift = 0;
                        elseif is_notok == 2
                            close all
                            j = j+1;
                            x_shift = 0;
                            y_shift = 0;
                        elseif is_notok == 3
                            x_shift = x_shift + sum(input(['Shift along x:']));
                            y_shift = y_shift + sum(input(['Shift along y:']));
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
                        elseif is_notok == 4
                            flip_back = 1-flip_back;
                            close all
                        elseif is_notok == 5
                            rot_back = rot_back+sum(input(['rotation:']));
                            close all
                        elseif is_notok == 6
                            scale_ = scale_+sum(input(['scale pos/neg (1/-1):']));
                            close all
                        elseif is_notok == 7
                            close all
                            x_shift = 0;
                            y_shift = 0;
                            i = 100;
                            j = 100;
                            is_notok = 1;
                        end
                        disp('pause')
                        if z > 1
                            save(temp_filename,'*','-v7.3');
                        end
                        pause
                    else
                        j = j+1;
                    end
                end
                if is_notok == 2
                    i = i+1;
                    is_notok = [];
                end
            end
        end
        if c == length(gc_conditions)
            loaded_c = 0;
        end
    end
end

%%%% JUNK
% % first, let's get the stimuli, compute the growth-cones and pick the cues
% for i = 1:length(imgList)
%     isok = 1;
%     while str2mat(isok)
%         I = imread([animals_dir,imgList{i}]);
%
%         I = im2bw(I);
%         I = flipdim(I,1);
%         [all_centers, all_radii, X, Y] = growth_cones_filling(I,th,1);
%
%         close all
%         plot(X,Y,'k','LineWidth',2)
%         hold on
%         viscircles(all_centers,all_radii);
%         set(gca,'DataAspectRatio', [1 1 1]);
%         axis off
%         title('Pick the 1st cue');
%
%         [s(1),s(2)] = getpts;
%         close all
%
%         plot(X,Y,'k','LineWidth',2)
%         hold on
%         viscircles(all_centers,all_radii);
%         scatter(s(1),s(2),'filled')
%         set(gca,'DataAspectRatio', [1 1 1]);
%         axis off
%         title('Pick the 2nd cue - 1st path');
%
%         [t_1(1),t_1(2)] = getpts;
%         close all
%
%         plot(X,Y,'k','LineWidth',2)
%         hold on
%         viscircles(all_centers,all_radii);
%         scatter(s(1),s(2),'filled')
%         scatter(t_1(1),t_1(2),'filled')
%         set(gca,'DataAspectRatio', [1 1 1]);
%         axis off
%         title('Pick the 2nd cue - 2nd path');
%
%         [t_2(1),t_2(2)] = getpts;
%         close all
%
%         [gc_graph, A] = growth_cones_graph(I, all_centers, all_radii);
%         [gc_dist, gc_path, which_s, which_t] = growth_cones_distance(s, t_1, gc_graph, all_centers, all_radii);
%         [gc_dist2, gc_path2, which_s2, which_t2] = growth_cones_distance(s, t_2, gc_graph, all_centers, all_radii);

%         figure
%         plot(X,Y,'k','LineWidth',2)
%         hold on
%         viscircles(all_centers,all_radii);
%         viscircles(all_centers(gc_path,:),all_radii(gc_path),'Color','b');
%         viscircles(all_centers(gc_path2,:),all_radii(gc_path2),'Color','g');
%         scatter(s(1),s(2),'filled')
%         scatter(t_1(1),t_1(2),'filled')
%         scatter(t_2(1),t_2(2),'filled')
%         set(gca,'DataAspectRatio', [1 1 1]);
%         axis off
%         isok = input(['distance 1: ',mat2str(gc_dist),'gc ...distance 2: ',mat2str(gc_dist2),'gc ...not ok? [1 = True]']);
%         close all
%
%         imgs_info(i).X = X;
%         imgs_info(i).Y = Y;
%         imgs_info(i).first_cue = s;
%         imgs_info(i).second_cues{1} = t_1;
%         imgs_info(i).second_cues{2} = t_2;
%         imgs_info(i).all_centers = all_centers;
%         imgs_info(i).all_radii = all_radii;
%         imgs_info(i).gc_dists{1} = gc_dist;
%         imgs_info(i).gc_dists{2} = gc_dist2;
%         imgs_info(i).gc_paths{1} = gc_path;
%         imgs_info(i).gc_paths{2} = gc_path2;
%     end
% end
%
% gc_sizes = nan([length(imgList) length(gc_conditions) 2]);
% for i = 1:length(imgList)
%     clear temp_paths
%     temp_paths{1} = imgs_info(i).all_radii(imgs_info(i).gc_paths{1});
%     temp_paths{2} = imgs_info(i).all_radii(imgs_info(i).gc_paths{2});
%     c = 1;
%     for j = gc_conditions
%         for z = 1:2
%             if length(temp_paths{z}) > j
%                 gc_sizes(i,c,z) = temp_paths{z}(j);
%             end
%         end
%         c = c+1;
%     end
% end


%
% th = 0:pi/180:2*pi;
% z = 1;
% pic_count = zeros([length(imgList) 2]);
% array_RF_sz = 40;
% for array = 1%arrays
%     clear temp_cents array_RF_x array_RF_y array_RF_sz best_sizes
%     if ~ismember(array,arrays_notsel)
%         load([RFs_array,'array',num2str(array),'_good_rfs_selection.mat'])
%         temp_cents = nanmedian([centrex(fin_goods);centrey(fin_goods)],2);
%         array_RF_x  = temp_cents(1);
%         array_RF_y  = temp_cents(2);
%         array_RF_sz  = median(mean([szx(fin_goods);szy(fin_goods)]));
%     else
%         load([RFs_array,'array',num2str(array),'_good_rfs.mat'])
%         temp_cents = nanmedian([centrex;centrey],2);
%         array_RF_x  = temp_cents(1);
%         array_RF_y  = temp_cents(2);
%         array_RF_sz  = median(mean([szx;szy]));
%     end
%     best_sizes = abs(array_RF_sz-gc_sizes);
%     for c = 1:length(gc_conditions)
%         counter = 1;
%         new_back = 1;
%         c
%         while counter > 0 && counter < length(imgList)
%             counter
%             clear temp_b_sizes pic_ path_ temp_center
%             temp_b_sizes = squeeze(best_sizes(:,c,:));
%             [pic_,path_] = find(temp_b_sizes == min(temp_b_sizes(:)));
%             if length(path_) > 1
%                 path_ = randperm(2,1);
%             end
%             is_notok=1;
%             while is_notok
%                 if counter > 0
%                     [~,dd] = sort(temp_b_sizes(:,path_));
%                     pic_ = dd(counter);
%                 else
%                     if length(pic_) > 1
%                         pic_ = pic_(find(pic_count(pic_,path_) == min(pic_count(pic_,path_)),1));
%                     end
%                 end
%                 temp_ratio = array_RF_sz/gc_sizes(pic_,c,path_);
%                 temp_center = imgs_info(pic_).all_centers(imgs_info(pic_).gc_paths{path_}(gc_conditions(c)),:).*temp_ratio;
%                 temp_X = imgs_info(pic_).X.*temp_ratio - (temp_center(1) - array_RF_x);
%                 temp_X_flip = -(imgs_info(pic_).X.*temp_ratio - temp_center(1)) + array_RF_x;
%                 temp_Y = imgs_info(pic_).Y.*temp_ratio - temp_center(2) + array_RF_y;
%                 temp_Y_flip = temp_Y;
%                 bads = ~inpoly([temp_X temp_Y],[-HX -HY; HX -HY; HX HY; -HX HY]);
%                 if sum(bads) > 0
%                     temp_X(bads)=max(temp_X(bads),-HX+1); temp_X(bads)=min(temp_X(bads),HX-1);
%                     temp_Y(bads)=max(temp_Y(bads),-HY+1); temp_Y(bads)=min(temp_Y(bads),HY-1);
%                 end
%                 bads_flip = ~inpoly([temp_X_flip temp_Y_flip],[-HX -HY; HX -HY; HX HY; -HX HY]);
%                 if sum(bads_flip) > 0
%                     temp_X_flip(bads)=max(temp_X_flip(bads),-HX+1); temp_X_flip(bads)=min(temp_X_flip(bads),HX-1);
%                     temp_Y_flip(bads)=max(temp_Y_flip(bads),-HY+1); temp_Y_flip(bads)=min(temp_Y_flip(bads),HY-1);
%                 end
%                 temp_s = imgs_info(pic_).first_cue.*temp_ratio - (temp_center - [array_RF_x array_RF_y]);
%                 temp_s_flip(1) = -(imgs_info(pic_).first_cue(1).*temp_ratio - temp_center(1)) + array_RF_x; temp_s_flip(2) = temp_s(2);
%                 temp_t = imgs_info(pic_).second_cues{path_}.*temp_ratio - (temp_center - [array_RF_x array_RF_y]);
%                 temp_t_flip(1) = -(imgs_info(pic_).second_cues{path_}(1).*temp_ratio - temp_center(1)) + array_RF_x; temp_t_flip(2) = temp_t(2);
%
%                 if inpoly(temp_s,[temp_X,temp_Y]) && inpoly(temp_t,[temp_X,temp_Y])
%                     if new_back
%                         pot_backs = 1:18; pot_backs(pic_) = [];
%                         back_idx = pot_backs(randperm(17,1));
%                         x_shift = 0;
%                         y_shift = 0;
%                     end
%
%                     temp_trasl_back = imgs_info(back_idx).first_cue.*temp_ratio - temp_s + [x_shift y_shift];
%                     %                     temp_trasl_back = [x_shift y_shift];
%                     temp_X_back = imgs_info(back_idx).X.*temp_ratio - temp_trasl_back(1);
%                     temp_Y_back = imgs_info(back_idx).Y.*temp_ratio - temp_trasl_back(2);
%                     %                     bads_screen = ~inpoly([temp_X_back temp_Y_back],[-HX -HY; HX -HY; HX HY; -HX HY]);
%                     bads = ~inpoly([temp_X_back temp_Y_back],[-HX -HY; HX -HY; HX HY; -HX HY]);
%                     xcircle_RF = array_RF_sz * cos(th) + array_RF_x;
%                     ycircle_RF = array_RF_sz * sin(th) + array_RF_y;
%                     %                     bads_RF = ~inpoly([temp_X_back temp_Y_back],[xcircle_RF; ycircle_RF]');
%                     %                     bads = bads_screen | bads_RF;
%                     if sum(bads) > 0
%                         is_notok = 1;
%                     else
%
%
%                         plot(temp_X,temp_Y,'k','LineWidth',2);
%                         hold on
%                         scatter(temp_s(1),temp_s(2),'filled')
%                         scatter(temp_t(1),temp_t(2),'filled')
%                         plot(xcircle_RF, ycircle_RF);
%                         %
%                         %                         viscircles(imgs_info(pic_).all_centers(imgs_info(pic_).gc_paths{path_}(gc_conditions(c)),:).*temp_ratio-(temp_center - [array_RF_x array_RF_y]) ...
%                         %                             ,imgs_info(pic_).all_radii(imgs_info(pic_).gc_paths{path_}(gc_conditions(c))).*temp_ratio,'Color','b');
%                         plot(temp_X_back,temp_Y_back,'b','LineWidth',2);
%                         set(gca,'DataAspectRatio', [1 1 1]);
%
%                         dist_cue_fix = norm(temp_t);
%                         xcircle_fix = dist_cue_fix * cos(th);
%                         ycircle_fix = dist_cue_fix * sin(th);
%                         plot(xcircle_fix, ycircle_fix);
%                         %                         [t_back_x,t_back_y] = getpts;
%                         dist_cue_temp = norm(temp_s-temp_t);
%                         xcircle = dist_cue_temp * cos(th) + temp_s(1);
%                         ycircle = dist_cue_temp * sin(th) + temp_s(2);
%                         [a,b] = circcirc(temp_s(1),temp_s(2),dist_cue_temp,0,0,norm(temp_t));
%                         if norm([a(1) b(1)]-temp_t) > norm([a(2) b(2)]-temp_t)
%                             t_2 = [a(1) b(1)];
%                         else
%                             t_2 = [a(2) b(2)];
%                         end
%                         t_back_x = t_2(1);
%                         t_back_y = t_2(2);
%                         plot(xcircle, ycircle);
%                         %                         temp_t2_flip(1) = 2*array_RF_x-temp_t2(1); temp_t2_flip(2) = temp_t2(2);
%
%                         %                         cue_to_circle = distance2curve([xcircle; ycircle]',[t_back_x t_back_y]);
%                         scatter(t_2(1),t_2(2),'filled')
%                         viscircles(imgs_info(pic_).all_centers(imgs_info(pic_).gc_paths{path_}(gc_conditions(c)),:).*temp_ratio-(temp_center - [array_RF_x array_RF_y]) ...
%                             ,imgs_info(pic_).all_radii(imgs_info(pic_).gc_paths{path_}(gc_conditions(c))).*temp_ratio,'Color','b');
%                         is_notok = input(['...not ok? [1 = True; 2 = change baseline; 3 = shift back]']);
%                         close all
%                         if isempty(is_notok)
%                             pic_count(pic_,path_) = pic_count(pic_,path_)+1;
%                             new_back = 1;
%                             counter = 0;
%                             disp('Done!')
%                         elseif is_notok == 1
%                             new_back = 1;
%                         elseif is_notok == 2
%                             counter = counter+1;
%                             new_back = 1;
%                             is_notok = 1;
%                         elseif is_notok == 3
%                             x_shift = input(['Shift along x:']);
%                             y_shift = input(['Shift along y:']);
%                             new_back = 0;
%                         end
%                     end
%                 else
%                     if c <= length(gc_conditions)
%                         counter = counter+1;
%                         is_notok = 1;
%                     end
%                 end
%             end
%         end
%     end
% end


%                     % useless
%                     dist_cue_fix = norm(t_1);
%                     dist_cue_temp = norm(s-t_1);
%                     [a,b] = circcirc(s(1),s(2),dist_cue_temp,0,0,norm(t_1));
%                     if norm([a(1) b(1)]-t_1) > norm([a(2) b(2)]-t_1)
%                         t_2 = [a(1) b(1)];
%                     else
%                         t_2 = [a(2) b(2)];
%                     end

%                     vars = [s(1),s(2),t_1(1),t_1(2),t_2(1),t_2(2),x_shift,y_shift]';