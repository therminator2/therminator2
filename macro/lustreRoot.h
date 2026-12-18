#ifndef LUSTRE_ROOT_H
#define LUSTRE_ROOT_H

// Paths on /lustre for the macros, usable both where /lustre is mounted directly (batch farm) and on the interactive
// nodes (lxi*, lxg*), where it is mounted with sshfs in /u/<user>/lustre

#include <TString.h>
#include <TSystem.h>
#include <iostream>

// Name of the user running the macro: from USER, else from the system
inline TString userName()
{
    const char *user = gSystem->Getenv("USER");
    if (user != nullptr && *user != '\0') {
        return user;
    }
    UserGroup_t *info = gSystem->GetUserInfo();
    TString name = info != nullptr ? info->fUser : "";
    delete info;
    return name;
}

// Root of /lustre: /lustre on the batch farm, /u/<user>/lustre on the interactive nodes lxi* and lxg* (found once)
inline TString lustreRoot()
{
    static TString root;
    if (root.IsNull()) {
        TString hostname = gSystem->HostName();
        bool onbatchfarm = !hostname.BeginsWith("lxi") && !hostname.BeginsWith("lxg");
        std::cout << "HOST NAME IS " << hostname << ", this is " << (onbatchfarm ? "on batchfarm." : "local machine.")
                  << std::endl;
        root = onbatchfarm ? TString("/lustre") : "/u/" + userName() + "/lustre";
    }
    return root;
}

// Directory of the user on /lustre: <lustreRoot>/hades/user/<user>
inline TString lustreUserDir()
{
    return lustreRoot() + "/hades/user/" + userName();
}

#endif
