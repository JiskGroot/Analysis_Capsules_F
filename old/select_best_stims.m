monkey = 'monkeyN';
stim_dir = ['\\vs03\vs03-vandc-2\Object_attention\Shapes\_stims\',monkey,'\'];
temp_filename = ['\\vs03\vs03-vandc-2\Object_attention\Shapes\_stims\',monkey,'\_temps\TEMP.mat'];
gc_conditions = [2,4,6,8];
% arrays = [1,2,3,4,5,8,9,10,101];
arrays = [1,2,3,4];
% arrays = [5];

load(temp_filename,'all_coords','tetha');
for array = arrays
    disp(['%%% %%% Array ',num2str(array)])
    name_array = ['array_',num2str(array)];
    for c = 1:length(gc_conditions)
        cones = gc_conditions(c);
        disp(['%%% Cone ',num2str(cones)])
        name_c = ['cones_',num2str(cones)];
        for z = 1:length(all_coords.(name_array).(name_c))
            disp(['% Z ',num2str(z)])
            figure('Position', [0 50 1000 950])
            coords = all_coords.(name_array).(name_c){z};
            if ~isempty(coords)
                temp_X = coords.X_fig;
                temp_Y = coords.Y_fig;
                temp_X_flip = coords.X_fig_flip;
                temp_Y_flip = coords.Y_fig_flip;
                temp_X2 = coords.X_back;
                temp_Y2 = coords.Y_back;
                temp_X_flip2 = coords.X_back_flip;
                temp_Y_flip2 = coords.Y_back_flip;
                temp_s = coords.s;
                temp_t = coords.t_fig;
                temp_t2 = coords.t_back;
                temp_s_flip = coords.s_flip;
                temp_t_flip = coords.t_fig_flip;
                temp_t2_flip = coords.t_back_flip;
                
                dist_cue_temp = norm(temp_s-temp_t);
                dist_cue_fix = norm(temp_t);
                xcircle = dist_cue_temp * cos(tetha) + temp_s(1);
                ycircle = dist_cue_temp * sin(tetha) + temp_s(2);
                xcircle_fix = dist_cue_fix * cos(tetha);
                ycircle_fix = dist_cue_fix * sin(tetha);
  
                dist_cue_s = norm(temp_s);
                [a,b] = circcirc(temp_t_flip(1),temp_t_flip(2),dist_cue_temp,temp_t2_flip(1),temp_t2_flip(2),dist_cue_temp);
                temp_s_flip = [a(1) b(1)];
%                 
                dist_cue_fix_flip = norm(temp_t_flip);
                dist_cue_temp_flip = norm(temp_s_flip-temp_t_flip);
                xcircle_fix_flip = dist_cue_fix_flip * cos(tetha);
                ycircle_fix_flip = dist_cue_fix_flip * sin(tetha);
                xcircle_flip = dist_cue_temp_flip * cos(tetha) + temp_s_flip(1);
                ycircle_flip = dist_cue_temp * sin(tetha) + temp_s_flip(2);
                
                nexttile
                plot(temp_X,temp_Y,'k','LineWidth',2);
                hold on
                scatter(temp_s(1),temp_s(2),'filled','c')
                scatter(temp_t(1),temp_t(2),'filled','g')
                scatter(temp_t2(1),temp_t2(2),'filled','r')
                plot(temp_X2,temp_Y2,'b','LineWidth',2);
                plot(xcircle, ycircle);
                plot(xcircle_fix, ycircle_fix);
                text(-200,-200,mat2str(round(norm(temp_t2-temp_t))))
                plot([-HX; HX; HX; -HX; -HX],[-HY; -HY; HY; HY; -HY],'r-','LineWidth',2)
                scatter(0,0,'filled','k')
                axis off
                set(gca,'DataAspectRatio', [1 1 1]);
                
                nexttile
                plot(temp_X_flip,temp_Y_flip,'k','LineWidth',2);
                hold on
                scatter(temp_s_flip(1),temp_s_flip(2),'filled','c')
                scatter(temp_t_flip(1),temp_t_flip(2),'filled','g')
                scatter(temp_t2_flip(1),temp_t2_flip(2),'filled','r')
                plot(temp_X_flip2,temp_Y_flip2,'b','LineWidth',2);
                plot(xcircle_RF, ycircle_RF,'g','LineWidth',2);
                plot(xcircle_flip, ycircle_flip);
                plot(xcircle_fix_flip, ycircle_fix_flip);
                scatter(0,0,'filled','k')
                plot([-HX; HX; HX; -HX; -HX],[-HY; -HY; HY; HY; -HY],'r-','LineWidth',2)
                set(gca,'DataAspectRatio', [1 1 1]);
                axis off
                drawnow
                
                s_flip_ok = input('s_flip ok?');
                
                if ~s_flip_ok
                    temp_s_flip = [a(2) b(2)];
                end
                coords.s_flip = temp_s_flip;
%                 all_coords.(name_array).(name_c){z} = coords;
            end
        end
        pause
%         goods_coords(array,c) = sum(input('best z?'));
        close all
    end
end

% save([stim_dir,'good_coords.mat'],'goods_coords','all_coords','-v7.3')