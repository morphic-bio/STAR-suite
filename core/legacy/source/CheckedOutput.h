#ifndef STAR_CHECKED_OUTPUT_H
#define STAR_CHECKED_OUTPUT_H

#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

namespace star {

// Regular files are installed only after both input and output have closed.
// Devices and pipes have to be written directly. Never rename over them.
class CheckedOutput {
    std::string destination_, directory_, path_;
    mode_t mode_ = 0;
    bool replace_ = false;
public:
    CheckedOutput() = default;
    CheckedOutput(const CheckedOutput&) = delete;
    CheckedOutput& operator=(const CheckedOutput&) = delete;
    ~CheckedOutput() {
        if (!directory_.empty()) {
            if (!path_.empty()) std::remove(path_.c_str());
            rmdir(directory_.c_str());
        }
    }
    const std::string& path() const { return path_; }

    bool prepare(const std::string& dest, const std::vector<std::string>& inputs,
                 std::string* error) {
        destination_ = dest;
        struct stat output;
        if (stat(dest.c_str(), &output) == 0) {
            for (const auto& name : inputs) {
                struct stat source;
                if (stat(name.c_str(), &source) != 0) {
                    if (error) *error = "Cannot inspect input: " + name;
                    return false;
                }
                if (source.st_dev == output.st_dev && source.st_ino == output.st_ino) {
                    if (error) *error = "Output overlaps input: " + name;
                    return false;
                }
            }
            if (S_ISCHR(output.st_mode) || S_ISFIFO(output.st_mode)) {
                path_ = dest;
                return true;
            }
            replace_ = true;
            mode_ = output.st_mode & 0777;
            if (!S_ISREG(output.st_mode) || access(dest.c_str(), W_OK) != 0) {
                if (error) *error = "Cannot write output: " + dest;
                return false;
            }
        } else if (errno != ENOENT) {
            if (error) *error = "Cannot inspect output: " + dest;
            return false;
        }
        if (lstat(dest.c_str(), &output) == 0 && S_ISLNK(output.st_mode)) {
            if (error) *error = "Refusing to replace output symlink: " + dest;
            return false;
        }
        const auto slash = dest.rfind('/');
        std::string temp = (slash == std::string::npos ? "" : dest.substr(0, slash + 1)) + ".star-output-XXXXXX";
        if (!mkdtemp(&temp[0])) {
            if (error) *error = "Cannot stage output: " + dest;
            return false;
        }
        directory_ = temp;
        path_ = temp + "/data";
        return true;
    }

    bool publish(std::string* error) {
        if (directory_.empty()) return true;
        if ((replace_ && chmod(path_.c_str(), mode_) != 0) ||
            std::rename(path_.c_str(), destination_.c_str()) != 0) {
            if (error) *error = "Failed to install output: " + destination_;
            return false;
        }
        path_.clear();
        return true;
    }
};

} // namespace star
#endif
