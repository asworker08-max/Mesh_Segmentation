cmake_minimum_required(VERSION 3.15)
project(Mesh_Segmentation)

set(CMAKE_CXX_STANDARD 17)

# 查找 vcpkg 安装的包
find_package(OpenMesh REQUIRED)

add_executable(my-app src/main.cpp)
target_link_libraries(my-app PRIVATE OpenMesh::Core)
target_include_directories(my-app PRIVATE 
    ${CMAKE_CURRENT_SOURCE_DIR}/include   # 您的项目头文件
)