#include "../include/Hierarchical.h"
#include "../include/MeshPrepare.h"
#include "../include/Writer.h"

#include <iostream>
#include <filesystem>

string getFileName() {
    int num;
    string filename;
    do {
        cout << "请输入测试文件编号（0-10）：" ;
        try {
            cin >> num;
        }
        catch (...) {
            cout << "输入错误，请重新输入" << endl;
            continue;
        }
        if (num < 0 || num > 10) {
            cout << "输入错误，请重新输入" << endl;
            continue;
        }
        if (num == 0) {
            filename = "../data/0.ply";
        }
        else {
            filename = "../data/off/" + to_string(num) + ".off";
        }
        cout << endl;
        break;
    } while (true);

    return filename;
}


int main() {

    string filename = getFileName();
    cout << "读取文件：" << filename << endl;
    
    //预处理
    auto mesh = MeshPrepare::MeshReader(filename);
    auto [GeoD, AngD, avg_GeoD, avg_AngD] = MeshPrepare::get_ff_Dist(mesh);
    auto graph = MeshPrepare::getDualGraph(mesh, GeoD, AngD, avg_GeoD, avg_AngD);
    auto Dist = MeshPrepare::getDist(graph);
    //层次分解
    bool log = true;    //是否记录分割过程
    bool binary = true; //两路/k路分解
    auto Ss = Hierarchical::HierDecompose(mesh, Dist, AngD, binary, log);
    //输出为ply文件
    Writer::writePly(Ss, mesh, "../output/output.ply");
    cout<<"结果已保存至../output/output.ply"<<endl;
    if (log) {
        cout << "分解过程已保存至../output/log/" << endl;
    }
    system("pause");
    return 0;
}



