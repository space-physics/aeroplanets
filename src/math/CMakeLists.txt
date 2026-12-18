add_library(mathfun OBJECT chapman.cpp mathflux.cpp mathrandom.cpp umathfunction.cpp logging.cpp mathfunction.cpp mathstring.cpp)
target_link_libraries(mathfun PUBLIC Boost::regex Boost::headers)
target_include_directories(mathfun PUBLIC ${PROJECT_SOURCE_DIR}/src)
