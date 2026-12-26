document.addEventListener("DOMContentLoaded", function () {
  if (!localStorage.getItem("theme")) {
    localStorage.setItem("theme", "light");
    document.documentElement.setAttribute("data-bs-theme", "light");
  }
  /* Hide the duplicate logo that pkgdown automatically injects into the home page header */
.page-header img.logo {
  display: none;
}
});
