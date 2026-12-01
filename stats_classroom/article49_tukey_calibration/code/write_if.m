% 仅在用户开启保存时写出结果。
function write_if(x,path,yes)
    if yes
        writetable(x,path);
    end
end
