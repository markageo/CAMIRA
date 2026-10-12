#ifndef CAMIRA_IOTOOLS
#define CAMIRA_IOTOOLS

#include <string>
#include <filesystem>

namespace CAMIRA 
{

namespace CORE
{

namespace IOTOOLS
{

    // Convert string to given numeric type T.
    template <typename T> T 
    String2Type(const std::string &str)
    {
        // NOTE: This does not work for ints in scientific notation.
        std::istringstream strstream(str);
        T num;
        strstream >> num;
        return num;
    }



    // Return string with no whitespace
    inline std::string RemoveWhitespace( std::string str )
    {
        str.erase(remove_if(str.begin(), str.end(), isspace), str.end());
        return str;
    }



    // Return relative path to given filename (LINUX FILESYSTEMS ONLY)
    inline std::string RelativePath( const std::string &filename ) 
    { 
        std::string::const_iterator stringIterator = filename.end();
        for ( /* NULL */ ; *stringIterator != '/' && stringIterator != filename.begin(); stringIterator--) {};
        return std::string( filename.begin(), stringIterator );
    }



    // Remove file extension
    inline std::string RemoveFileExtension( const std::string &filename,
                                            const std::string &fileExtension )
    {
        // Check if there is a .vtk extension and remove it
        size_t lastPointPosition = filename.find_last_of(".");
        if ( lastPointPosition == std::string::npos ) {
            return filename;
        }
        if ( filename.substr( lastPointPosition ) == fileExtension ) {
            return filename.substr( 0, lastPointPosition );
        }
        return filename;
    }



    // If a path is not an absolute path, add the given directory to it
    inline void PrependRelativePath( std::string &pathString,
                                     const std::string &directoryToPrependString )
    {
        std::filesystem::path path( pathString );

        if ( !path.is_absolute() && !directoryToPrependString.empty() ) {
            std::filesystem::path full = std::filesystem::path( directoryToPrependString ) / path;
            std::error_code ec;
            std::filesystem::path canon = std::filesystem::weakly_canonical( full, ec );
            pathString = ( ec ? std::filesystem::absolute( full ) : canon ).string();
        }
    }



    // Check if parent path exists, if not, create the path
    inline void CreatePathIfDoesNotExist( const std::string &fileDir ) 
    {
        std::filesystem::path filepath = std::string(fileDir);
        if ( filepath.parent_path().empty() ) { // The user can specify the exectuable path
            return;
        }

        std::filesystem::create_directory( filepath.parent_path() );    // Will throw an error 
    }

}   // end namespace IOTOOLS

}   // end namespace CORE

}   // end namespace CAMIRA





#endif // CAMIRA_IOTOOLS
