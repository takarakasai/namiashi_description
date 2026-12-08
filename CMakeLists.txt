cmake_minimum_required(VERSION 3.5)
project(namiashi_description)

find_package(catkin REQUIRED)

catkin_package()

install(DIRECTORY launch meshes urdf mjcf
  DESTINATION ${CATKIN_PACKAGE_SHARE_DESTINATION})
