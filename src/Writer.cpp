#include "../include/Writer.h"

#include <random>
#include <OpenMesh/Core/IO/MeshIO.hh>

void Writer::writePly(const vector<S>& Ss, PolyMesh mesh, const string& filename) {
    // 请求顶点颜色属性
    if (!mesh.has_face_colors()) {
        mesh.request_face_colors();
    }

    // 初始化所有颜色为黑色
    for (PolyMesh::FaceIter f_it = mesh.faces_begin(); f_it != mesh.faces_end(); ++f_it) {
        mesh.set_color(*f_it, OpenMesh::Vec3uc(0, 0, 0));
    }

    // 使用更好的随机数生成器
    random_device rd;
    mt19937 gen(rd());
    uniform_int_distribution<int> dis(50, 255);

    // 为每个分类生成颜色
    vector<OpenMesh::Vec3uc> class_colors(Ss.size());
    for (size_t i = 0; i < Ss.size(); ++i) {
        class_colors[i] = OpenMesh::Vec3uc(dis(gen), dis(gen), dis(gen));
    }

    // 创建面到分类的映射
    vector<int> face_class(mesh.n_faces(), -1);
    for (size_t class_idx = 0; class_idx < Ss.size(); ++class_idx) {
        for (int face_idx : Ss[class_idx]) {
            if (face_idx >= 0 && face_idx < mesh.n_faces()) {
                face_class[face_idx] = class_idx;
            }
        }
    }

    // 设置颜色
    for (PolyMesh::FaceIter f_it = mesh.faces_begin(); f_it != mesh.faces_end(); ++f_it) {
        int f_idx = f_it->idx();
        mesh.set_color(*f_it, class_colors[face_class[f_idx]]);
    }

    // 设置写入选项
    OpenMesh::IO::Options opt;
    opt += OpenMesh::IO::Options::FaceColor;

    // 写入PLY文件
    if (!OpenMesh::IO::write_mesh(mesh, filename, opt)) {
        cerr << "Error writing mesh to " << filename << endl;
    }
}
