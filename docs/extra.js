document.addEventListener("DOMContentLoaded", function () {
  if (!localStorage.getItem("theme")) {
    localStorage.setItem("theme", "light");
    document.documentElement.setAttribute("data-bs-theme", "light");
  }
});
